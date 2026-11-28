#include "cyphys/Cyphys.h"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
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
        << "  cyphys_cli cook <input.obj|demo-grid|demo-box> <output.cyphys> [--mode=mesh|convex]\n"
        << "  cyphys_cli inspect <file.cyphys>\n"
        << "  cyphys_cli bench [--bodies=500] [--frames=120] [--threads=4]\n"
        << "  cyphys_cli verify-determinism [--frames=300] [--threads=4]\n";
}

bool loadSimpleObj(const std::string& path, cyphys::cook::MeshInput& out) {
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        std::string tok;
        ss >> tok;
        if (tok == "v") {
            float x = 0, y = 0, z = 0;
            ss >> x >> y >> z;
            out.vertices.push_back({x, y, z});
        } else if (tok == "f") {
            std::vector<uint32_t> face;
            std::string item;
            while (ss >> item) {
                const size_t slash = item.find('/');
                const int idx = std::stoi(item.substr(0, slash));
                if (idx > 0) face.push_back(static_cast<uint32_t>(idx - 1));
            }
            for (size_t i = 1; i + 1 < face.size(); ++i) {
                out.indices.push_back(face[0]);
                out.indices.push_back(face[i]);
                out.indices.push_back(face[i + 1]);
            }
        }
    }
    return !out.vertices.empty() && !out.indices.empty();
}

cyphys::cook::MeshInput makeDemoGrid(int n) {
    cyphys::cook::MeshInput input;
    for (int z = 0; z <= n; ++z) {
        for (int x = 0; x <= n; ++x) {
            input.vertices.push_back({
                static_cast<float>(x) - static_cast<float>(n) * 0.5f,
                0.2f * std::sin(static_cast<float>(x) * 0.5f) * std::cos(static_cast<float>(z) * 0.5f),
                static_cast<float>(z) - static_cast<float>(n) * 0.5f,
            });
        }
    }
    for (int z = 0; z < n; ++z) {
        for (int x = 0; x < n; ++x) {
            const uint32_t i00 = static_cast<uint32_t>(z * (n + 1) + x);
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
    if (argc < 4) {
        printUsage();
        return 2;
    }
    const std::string src = argv[2];
    const std::string dst = argv[3];
    std::string mode = "mesh";
    for (int i = 4; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg.rfind("--mode=", 0) == 0) mode = arg.substr(7);
    }

    std::shared_ptr<cyphys::Shape> shape;
    if (src == "demo-box") {
        shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.5f, 0.5f, 0.5f});
    } else {
        cyphys::cook::MeshInput input;
        if (src == "demo-grid") {
            input = makeDemoGrid(16);
        } else if (!loadSimpleObj(src, input)) {
            std::cerr << "Failed to load input OBJ: " << src << "\n";
            return 1;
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
    if (argc < 3) {
        printUsage();
        return 2;
    }
    std::ifstream in(argv[2], std::ios::binary | std::ios::ate);
    if (!in) {
        std::cerr << "Cannot open file: " << argv[2] << "\n";
        return 1;
    }
    const auto sz = in.tellg();
    in.seekg(0);
    std::vector<uint8_t> bytes(static_cast<size_t>(sz));
    in.read(reinterpret_cast<char*>(bytes.data()), sz);

    auto res = cyphys::cook::deserializeShape(bytes);
    if (!res.ok()) {
        std::cerr << "Invalid .cyphys file: " << res.status.message << "\n";
        return 1;
    }
    const auto& s = *res.value;
    const auto b = s.localBounds();
    std::cout << "File: " << argv[2] << " (" << bytes.size() << " bytes, checksum OK)\n";
    std::cout << "  ShapeType: " << shapeTypeName(s.type()) << " (flags=0x" << std::hex << s.flags() << std::dec << ")\n";
    std::cout << "  LocalBounds: min=(" << b.min.x << ", " << b.min.y << ", " << b.min.z
              << ") max=(" << b.max.x << ", " << b.max.y << ", " << b.max.z << ")\n";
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
                  << ", Volume: " << h.volume() << "\n";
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
    floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{100.0f, 1.0f, 100.0f});
    floorDesc.transform.position = {0.0, -1.0, 0.0};
    (void)world.createBody(floorDesc);

    auto box = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.4f, 0.4f, 0.4f});
    for (int i = 0; i < bodiesCount; ++i) {
        cyphys::BodyDesc bd;
        bd.motionType = cyphys::MotionType::Dynamic;
        bd.shape = box;
        bd.transform.position = {
            static_cast<double>((i % 10) - 5) * 2.5,
            1.0 + static_cast<double>(i / 10) * 1.05,
            static_cast<double>((i / 50) - 2) * 2.5,
        };
        (void)world.createBody(bd);
    }

    const auto t0 = std::chrono::steady_clock::now();
    for (int f = 0; f < frames; ++f) {
        world.step(1.0f / 60.0f);
    }
    const auto t1 = std::chrono::steady_clock::now();
    outMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return world.stateHash64();
}

int cmdBench(int argc, char** argv) {
    int bodies = 200;
    int frames = 120;
    int threads = 4;
    for (int i = 2; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg.rfind("--bodies=", 0) == 0) bodies = std::stoi(arg.substr(9));
        else if (arg.rfind("--frames=", 0) == 0) frames = std::stoi(arg.substr(9));
        else if (arg.rfind("--threads=", 0) == 0) threads = std::stoi(arg.substr(10));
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
    int frames = 300;
    int threads = 4;
    for (int i = 2; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg.rfind("--frames=", 0) == 0) frames = std::stoi(arg.substr(9));
        else if (arg.rfind("--threads=", 0) == 0) threads = std::stoi(arg.substr(10));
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
    if (argc < 2) {
        printUsage();
        return 0;
    }
    const std::string cmd = argv[1];
    if (cmd == "cook") return cmdCook(argc, argv);
    if (cmd == "inspect") return cmdInspect(argc, argv);
    if (cmd == "bench") return cmdBench(argc, argv);
    if (cmd == "verify-determinism") return cmdVerifyDeterminism(argc, argv);
    printUsage();
    return 2;
}
