#include <CyInsightLib/Macros.hpp>
#if CYINSIGHTLIB_ENABLED
#include <CyInsightLib/CyInsight.hpp>
#endif
#include "cyphys/Cyphys.h"

#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

void printUsage() {
    std::cout
        << "cyphys_cli v" << cyphys::versionString() << " (SIMD: "
        << cyphys::backendName(cyphys::resolveBackend()) << ")\n"
        << "Usage:\n"
        << "  cyphys_cli [--trace=<file.cytrace>] <command> [options]\n"
        << "  cyphys_cli --version\n"
        << "  cyphys_cli cook <input.obj|demo-grid|demo-box> <output.cyphys> [--mode=mesh|convex]\n"
        << "  cyphys_cli inspect <file.cyphys>\n"
        << "  cyphys_cli bench [--bodies=500] [--frames=120] [--threads=4]\n"
        << "  cyphys_cli verify-determinism [--frames=300] [--threads=4]\n"
        << "Frame and unit: +X forward, +Y right, +Z up, 1 unit = 1 cm (OBJ vertices are read as-is).\n";
}

/// Parses a whole decimal integer in [minValue, maxValue]; prints a clear error and returns false otherwise.
bool parseIntArg(const std::string& text, const char* what, int minValue, int maxValue, int& out) {
    int value = 0;
    const char* first = text.data();
    const char* last = text.data() + text.size();
    const auto res = std::from_chars(first, last, value);
    if (res.ec == std::errc::result_out_of_range && res.ptr == last) {
        std::cerr << "Out-of-range value for " << what << ": " << text
                  << " (expected " << minValue << ".." << maxValue << ")\n";
        return false;
    }
    if (text.empty() || res.ec != std::errc{} || res.ptr != last) {
        std::cerr << "Invalid value for " << what << ": '" << text << "' (expected an integer)\n";
        return false;
    }
    if (value < minValue || value > maxValue) {
        std::cerr << "Out-of-range value for " << what << ": " << value
                  << " (expected " << minValue << ".." << maxValue << ")\n";
        return false;
    }
    out = value;
    return true;
}

constexpr int kMaxThreads = 256;
constexpr int kMaxBodies = 100000;
constexpr int kMaxFrames = 10000000;

/// Minimal OBJ loader (v / f records, polygon fans, 1-based or negative relative indices).
/// Returns false with a message in `error` on malformed input.
bool loadSimpleObj(const std::string& path, cyphys::cook::MeshInput& out, std::string& error) {
    std::ifstream in(path);
    if (!in) {
        error = "cannot open file";
        return false;
    }
    std::string line;
    size_t lineNo = 0;
    std::vector<uint32_t> face;
    while (std::getline(in, line)) {
        ++lineNo;
        std::istringstream ss(line);
        std::string tok;
        ss >> tok;
        if (tok == "v") {
            float x = 0, y = 0, z = 0;
            if (!(ss >> x >> y >> z) || !cyskalyr::isFinite(x) || !cyskalyr::isFinite(y) || !cyskalyr::isFinite(z)) {
                error = "malformed vertex at line " + std::to_string(lineNo);
                return false;
            }
            out.vertices.push_back({x, y, z});
        } else if (tok == "f") {
            face.clear();
            std::string item;
            while (ss >> item) {
                const size_t slash = item.find('/');
                const std::string idxText = item.substr(0, slash);
                long long idx = 0;
                const auto res = std::from_chars(idxText.data(), idxText.data() + idxText.size(), idx);
                if (idxText.empty() || res.ec != std::errc{} || res.ptr != idxText.data() + idxText.size()) {
                    error = "malformed face index '" + item + "' at line " + std::to_string(lineNo);
                    return false;
                }
                const long long vCount = static_cast<long long>(out.vertices.size());
                const long long resolved = (idx > 0) ? (idx - 1) : (vCount + idx); // negative = relative
                if (idx == 0 || resolved < 0 || resolved >= vCount) {
                    error = "face index " + std::to_string(idx) + " out of range at line " + std::to_string(lineNo);
                    return false;
                }
                face.push_back(static_cast<uint32_t>(resolved));
            }
            for (size_t i = 1; i + 1 < face.size(); ++i) {
                out.indices.push_back(face[0]);
                out.indices.push_back(face[i]);
                out.indices.push_back(face[i + 1]);
            }
        }
    }
    if (out.vertices.empty() || out.indices.empty()) {
        error = "no vertices or faces";
        return false;
    }
    return true;
}

/// Wavy n x n grid of 100 cm cells in XY, centred on the origin, heights along Z (up to +/-20 cm).
cyphys::cook::MeshInput makeDemoGrid(int n) {
    constexpr float kCell = 100.0f; // cm
    cyphys::cook::MeshInput input;
    for (int ix = 0; ix <= n; ++ix) {
        for (int iy = 0; iy <= n; ++iy) {
            input.vertices.push_back({
                (static_cast<float>(ix) - static_cast<float>(n) * 0.5f) * kCell,
                (static_cast<float>(iy) - static_cast<float>(n) * 0.5f) * kCell,
                20.0f * cyskalyr::sin(static_cast<float>(iy) * 0.5f)
                    * cyskalyr::cos(static_cast<float>(ix) * 0.5f),
            });
        }
    }
    for (int ix = 0; ix < n; ++ix) {
        for (int iy = 0; iy < n; ++iy) {
            const uint32_t i00 = static_cast<uint32_t>(ix * (n + 1) + iy);
            const uint32_t i10 = i00 + 1;
            const uint32_t i01 = i00 + static_cast<uint32_t>(n + 1);
            const uint32_t i11 = i01 + 1;
            input.indices.push_back(i00); input.indices.push_back(i01); input.indices.push_back(i10);
            input.indices.push_back(i10); input.indices.push_back(i01); input.indices.push_back(i11);
        }
    }
    return input;
}

int cmdCook(int argc, char** argv) {
    CYI_SCOPE("Cyphys/CLI/cook");
    if (argc < 4) {
        printUsage();
        return 2;
    }
    const std::string src = argv[2];
    const std::string dst = argv[3];
    std::string mode = "mesh";
    for (int i = 4; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg.rfind("--mode=", 0) == 0) {
            mode = arg.substr(7);
        } else {
            std::cerr << "Unknown cook option: " << arg << "\n";
            return 2;
        }
    }
    if (mode != "mesh" && mode != "convex") {
        std::cerr << "Invalid --mode: '" << mode << "' (expected mesh or convex)\n";
        return 2;
    }

    std::shared_ptr<cyphys::Shape> shape;
    if (src == "demo-box") {
        shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    } else {
        cyphys::cook::MeshInput input;
        if (src == "demo-grid") {
            input = makeDemoGrid(16);
        } else {
            std::string objError;
            if (!loadSimpleObj(src, input, objError)) {
                std::cerr << "Failed to load input OBJ: " << src << " (" << objError << ")\n";
                return 1;
            }
        }
        if (mode == "convex") {
            auto res = cyphys::cook::cookConvexHull(input.vertices);
            if (!res.ok()) {
                std::cerr << "cookConvexHull failed: " << res.status.message << "\n";
                return 1;
            }
            shape = res.value;
        } else {
            auto res = cyphys::cook::cookTriangleMesh(input);
            if (!res.ok()) {
                std::cerr << "cookTriangleMesh failed: " << res.status.message << "\n";
                return 1;
            }
            shape = res.value;
        }
    }

    std::vector<uint8_t> blob;
    auto st = cyphys::cook::serializeShape(*shape, blob);
    if (!st.ok()) {
        std::cerr << "serializeShape failed: " << st.message << "\n";
        return 1;
    }

    std::ofstream out(dst, std::ios::binary);
    if (!out) {
        std::cerr << "Failed to open output file: " << dst << "\n";
        return 1;
    }
    out.write(reinterpret_cast<const char*>(blob.data()), static_cast<std::streamsize>(blob.size()));
    out.close();
    if (!out) {
        std::cerr << "Failed to write output file: " << dst << "\n";
        return 1;
    }
    std::cout << "Cooked " << dst << " (" << blob.size() << " bytes)\n";
    return 0;
}

const char* shapeTypeName(cyphys::ShapeType t) {
    switch (t) {
    case cyphys::ShapeType::Sphere: return "Sphere";
    case cyphys::ShapeType::Box: return "Box";
    case cyphys::ShapeType::Capsule: return "Capsule";
    case cyphys::ShapeType::Cylinder: return "Cylinder";
    case cyphys::ShapeType::ConvexHull: return "ConvexHull";
    case cyphys::ShapeType::Compound: return "Compound";
    case cyphys::ShapeType::TriangleMesh: return "TriangleMesh";
    case cyphys::ShapeType::HeightField: return "HeightField";
    }
    return "Unknown";
}

int cmdInspect(int argc, char** argv) {
    CYI_SCOPE("Cyphys/CLI/inspect");
    if (argc < 3) {
        printUsage();
        return 2;
    }
    std::ifstream in(argv[2], std::ios::binary | std::ios::ate);
    if (!in) {
        std::cerr << "Cannot open file: " << argv[2] << "\n";
        return 1;
    }
    const std::streamoff sz = in.tellg();
    constexpr std::streamoff kMaxInspectBytes = std::streamoff{1} << 32; // 4 GiB sanity limit
    if (sz < 0) {
        std::cerr << "Cannot determine size of file: " << argv[2] << "\n";
        return 1;
    }
    if (sz > kMaxInspectBytes) {
        std::cerr << "File too large to inspect: " << argv[2] << "\n";
        return 1;
    }
    in.seekg(0);
    std::vector<uint8_t> bytes(static_cast<size_t>(sz));
    if (sz > 0 && (!in.read(reinterpret_cast<char*>(bytes.data()), static_cast<std::streamsize>(sz))
                   || in.gcount() != static_cast<std::streamsize>(sz))) {
        std::cerr << "Failed to read file: " << argv[2] << "\n";
        return 1;
    }

    auto res = cyphys::cook::deserializeShape(bytes);
    if (!res.ok()) {
        std::cerr << "Invalid .cyphys file: " << res.status.message << "\n";
        return 1;
    }
    const auto& s = *res.value;
    const auto b = s.localBounds();
    std::cout << "File: " << argv[2] << " (" << bytes.size() << " bytes, checksum OK)\n";
    std::cout << "  ShapeType: " << shapeTypeName(s.type()) << " (flags=0x" << std::hex << s.flags() << std::dec << ")\n";
    std::cout << "  LocalBounds (cm): min=(" << b.lower.x << ", " << b.lower.y << ", " << b.lower.z
              << ") max=(" << b.upper.x << ", " << b.upper.y << ", " << b.upper.z << ")\n";
    if (s.type() == cyphys::ShapeType::TriangleMesh) {
        const auto& m = static_cast<const cyphys::TriangleMeshShape&>(s);
        size_t activeEdgeCount = 0;
        for (const auto& t : m.triangles()) {
            activeEdgeCount += ((t.activeEdges & 1u) != 0) + ((t.activeEdges & 2u) != 0) + ((t.activeEdges & 4u) != 0);
        }
        std::cout << "  Vertices: " << m.vertices().size()
                  << ", Triangles: " << m.triangles().size()
                  << ", BVH8 nodes: " << m.bvh8Nodes().size()
                  << ", BVH4 nodes: " << m.bvh4Nodes().size()
                  << ", ActiveEdges: " << activeEdgeCount << "/" << (m.triangles().size() * 3) << "\n";
    } else if (s.type() == cyphys::ShapeType::ConvexHull) {
        const auto& h = static_cast<const cyphys::ConvexHullShape&>(s);
        std::cout << "  Vertices: " << h.vertices().size()
                  << ", Faces: " << h.faces().size()
                  << ", Volume: " << h.volume() << " cm^3\n";
    }
    return 0;
}

uint64_t runSceneHash(int bodiesCount, int frames, cyphys::IJobSystem* js, double& outMs) {
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = js;
    cfg.solver.substeps = 2;
    cfg.solver.velocityIterations = 4;
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{10000.0f, 10000.0f, 100.0f});
    floorDesc.transform.translation = {0.0, 0.0, -100.0};
    (void)world.createBody(floorDesc);

    auto box = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{40.0f, 40.0f, 40.0f});
    for (int i = 0; i < bodiesCount; ++i) {
        cyphys::BodyDesc bd;
        bd.motionType = cyphys::MotionType::Dynamic;
        bd.shape = box;
        bd.transform.translation = {
            static_cast<double>((i / 50) - 2) * 250.0,
            static_cast<double>((i % 10) - 5) * 250.0,
            100.0 + static_cast<double>(i / 10) * 105.0,
        };
        (void)world.createBody(bd);
    }

#if CYINSIGHTLIB_ENABLED
    static uint64_t nextTraceFrame = 0;
#endif
    const auto t0 = std::chrono::steady_clock::now();
    for (int f = 0; f < frames; ++f) {
        CYI_FRAME_BEGIN(nextTraceFrame);
        world.step(1.0f / 60.0f);
        CYI_FRAME_END();
#if CYINSIGHTLIB_ENABLED
        ++nextTraceFrame;
#endif
    }
    const auto t1 = std::chrono::steady_clock::now();
    outMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return world.stateHash64();
}

int cmdBench(int argc, char** argv) {
    CYI_SCOPE("Cyphys/CLI/bench");
    int bodies = 200;
    int frames = 120;
    int threads = 4;
    for (int i = 2; i < argc; ++i) {
        const std::string arg = argv[i];
        bool ok = false;
        if (arg.rfind("--bodies=", 0) == 0) ok = parseIntArg(arg.substr(9), "--bodies", 0, kMaxBodies, bodies);
        else if (arg.rfind("--frames=", 0) == 0) ok = parseIntArg(arg.substr(9), "--frames", 1, kMaxFrames, frames);
        else if (arg.rfind("--threads=", 0) == 0) ok = parseIntArg(arg.substr(10), "--threads", 1, kMaxThreads, threads);
        else std::cerr << "Unknown bench option: " << arg << "\n";
        if (!ok) return 2;
    }

    cyphys::WorkStealingJobSystem pool(static_cast<size_t>(threads));
    double ms = 0.0;
    const uint64_t h = runSceneHash(bodies, frames, &pool, ms);
    std::cout << "Bench: " << bodies << " bodies x " << frames << " frames (" << threads << " threads, SIMD="
              << cyphys::backendName(cyphys::resolveBackend()) << ")\n"
              << "  Total: " << std::fixed << std::setprecision(2) << ms << " ms ("
              << (ms / static_cast<double>(frames)) << " ms/frame), stateHash=0x"
              << std::hex << h << std::dec << "\n";
    return 0;
}

int cmdVerifyDeterminism(int argc, char** argv) {
    CYI_SCOPE("Cyphys/CLI/verifyDeterminism");
    int frames = 300;
    int threads = 4;
    for (int i = 2; i < argc; ++i) {
        const std::string arg = argv[i];
        bool ok = false;
        if (arg.rfind("--frames=", 0) == 0) ok = parseIntArg(arg.substr(9), "--frames", 1, kMaxFrames, frames);
        else if (arg.rfind("--threads=", 0) == 0) ok = parseIntArg(arg.substr(10), "--threads", 1, kMaxThreads, threads);
        else std::cerr << "Unknown verify-determinism option: " << arg << "\n";
        if (!ok) return 2;
    }

    cyphys::SerialJobSystem serial;
    cyphys::WorkStealingJobSystem pool(static_cast<size_t>(threads));
    double ms1 = 0.0, msN = 0.0;
    const uint64_t h1 = runSceneHash(60, frames, &serial, ms1);
    const uint64_t hN = runSceneHash(60, frames, &pool, msN);
    if (h1 == hN) {
        std::cout << "[PASS] Determinism verified bit-exact over " << frames << " frames (1T == "
                  << threads << "T, hash=0x" << std::hex << h1 << std::dec << ")\n";
        return 0;
    }
    std::cerr << "[FAIL] Determinism mismatch! 1T=0x" << std::hex << h1
              << " vs " << threads << "T=0x" << hN << std::dec << "\n";
    return 1;
}

} // namespace

int main(int argc, char** argv) {
    std::string traceFile;
    if (argc > 1 && std::string(argv[1]).rfind("--trace=", 0) == 0) {
        traceFile = std::string(argv[1]).substr(8);
        if (traceFile.empty()) {
            std::cerr << "--trace requires a nonempty output path\n";
            return 2;
        }
#if !CYINSIGHTLIB_ENABLED
        std::cerr << "Tracing is disabled; rebuild Cyphys with -DCYPHYS_TRACE=ON\n";
        return 2;
#endif
        for (int i = 1; i + 1 < argc; ++i) argv[i] = argv[i + 1];
        --argc;
        argv[argc] = nullptr;
    }
#if CYINSIGHTLIB_ENABLED
    // Session ownership belongs to the CLI. Libraries only emit into the host's session.
    // Command-local worlds and worker pools are destroyed before this session stops.
    cyi::Session traceSession;
    if (!traceFile.empty()) {
        cyi::Config config;
        config.file = traceFile;
        config.max_threads = kMaxThreads + 1;
        config.events_per_thread = 8192;
        std::string error;
        if (!traceSession.Start(config, error)) {
            std::cerr << "Cannot start tracing (command will continue): " << error << "\n";
        }
    }
#endif
    CYI_THREAD_NAME("Cyphys CLI");
    CYI_SCOPE("Cyphys/CLI/command");
    if (argc < 2) {
        printUsage();
        return 0;
    }
    const std::string cmd = argv[1];
    if (cmd == "--version") {
        std::cout << "cyphys_cli " << cyphys::versionString() << "\n";
        return 0;
    }
    if (cmd == "cook") return cmdCook(argc, argv);
    if (cmd == "inspect") return cmdInspect(argc, argv);
    if (cmd == "bench") return cmdBench(argc, argv);
    if (cmd == "verify-determinism") return cmdVerifyDeterminism(argc, argv);
    printUsage();
    return 2;
}
