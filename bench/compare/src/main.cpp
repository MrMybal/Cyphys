// cyphys_compare: runs the same scenes on Cyphys and on other physics engines, and reports timings
// next to quality measurements (penetration, joint error, stability, tunnelling, determinism).
#include "Backend.h"
#include "Metrics.h"
#include "Profile.h"
#include "SceneJson.h"
#include "Scenes.h"
#include "System.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#if defined(_WIN32)
#include <io.h>
#define COMPARE_ISATTY(fd) _isatty(fd)
#else
#include <unistd.h>
#define COMPARE_ISATTY(fd) isatty(fd)
#endif

namespace cmp {

namespace {
std::vector<BackendFactory>& extraBackends() {
    static std::vector<BackendFactory> extras;
    return extras;
}
} // namespace

BackendRegistrar::BackendRegistrar(std::string name,
                                   std::unique_ptr<Backend> (*make)(const EngineOptions&, std::string&)) {
    extraBackends().push_back({std::move(name), make});
}

const std::vector<BackendFactory>& backendRegistry() {
    static const std::vector<BackendFactory> factories = [] {
        std::vector<BackendFactory> f = {
            {"cyphys", makeCyphysBackend},
#if COMPARE_WITH_JOLT
            {"jolt", makeJoltBackend},
#endif
        };
        f.insert(f.end(), extraBackends().begin(), extraBackends().end());
        return f;
    }();
    return factories;
}

} // namespace cmp

namespace {

using namespace cmp;
using Clock = std::chrono::steady_clock;

struct Options {
    std::vector<std::string> engines;
    std::vector<std::string> scenes;
    std::vector<int> threads;
    int repeat = 3;
    int warmup = 10;
    int sampleEvery = 10;
    SceneParams params;
    std::map<std::string, EngineOptions> engineOptions;
    std::string out;
    std::string exportDir;
    uint64_t affinity = 0;
    bool highPriority = false;
    bool list = false;
    bool profile = false;
};

struct FrameStats {
    double totalMs = 0.0; // every frame
    double meanMs = 0.0;  // frames after the warmup
    double medianMs = 0.0;
    double p95Ms = 0.0;
    double maxMs = 0.0;
};

struct RunResult {
    std::string engine;
    std::string scene;
    int threads = 1;
    int repeat = 0;
    double setupMs = 0.0;
    double memoryMB = 0.0;
    FrameStats frames;
    Quality final;
    Quality peaks;
    // Query scenes.
    bool rays = false;
    double rayPassMs = 0.0; // best pass
    double mraysPerSecond = 0.0;
    RayStats rayStats;
    // --profile (Cyphys only, first repeat).
    std::vector<PhaseTime> phases;
};

void printHelp() {
    std::cout <<
        "cyphys_compare: the same scenes on Cyphys and other physics engines\n\n"
        "  --list                     scenes and engines built in\n"
        "  --engines=a,b              engines to run (default: all)\n"
        "  --scenes=a,b|all           scenes to run (default: all)\n"
        "  --threads=1,8              thread counts, the calling thread included (default: 1,8)\n"
        "  --repeat=3                 runs of each (engine, scene, threads); the median run is reported\n"
        "  --frames=N                 override every scene's frame count\n"
        "  --warmup=10                first frames left out of the per-frame statistics\n"
        "  --scale=1.0                multiply the body counts of the scaled scenes\n"
        "  --far=1e9                  offset of far_pyramid from the origin, cm (1e9 = 10,000 km)\n"
        "  --sample-every=10          frames between two quality samples (outside the timings)\n"
        "  --set=engine.key=value     engine option, repeatable (e.g. cyphys.substeps=2, jolt.velocitySteps=8)\n"
        "  --out=path/run             write path/run.json and path/run.csv\n"
        "  --export-scenes=dir        write the selected scenes as JSON and exit\n"
        "  --affinity=0xFFF           restrict the process to these logical CPUs (hex mask)\n"
        "  --high-priority            raise the process priority\n"
        "  --profile                  time per Cyphys phase (build preset windows-x64-profile)\n\n"
        "Units: cm, kg, s; +X forward, +Y right, +Z up (Cyngine). Engines convert internally.\n";
}

std::vector<std::string> splitList(const std::string& s) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ',')) {
        if (!item.empty()) out.push_back(item);
    }
    return out;
}

bool parseArgs(int argc, char** argv, Options& o) {
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto value = [&](const char* key, std::string& v) {
            const std::string k = std::string(key) + "=";
            if (a.rfind(k, 0) != 0) return false;
            v = a.substr(k.size());
            return true;
        };
        std::string v;
        try {
            if (a == "--help" || a == "-h") {
                printHelp();
                std::exit(0);
            } else if (a == "--list") o.list = true;
            else if (a == "--high-priority") o.highPriority = true;
            else if (a == "--profile") o.profile = true;
            else if (value("--engines", v)) o.engines = splitList(v);
            else if (value("--scenes", v)) o.scenes = splitList(v);
            else if (value("--threads", v)) {
                o.threads.clear();
                for (const auto& t : splitList(v)) o.threads.push_back(std::stoi(t));
            } else if (value("--repeat", v)) o.repeat = std::stoi(v);
            else if (value("--frames", v)) o.params.frames = std::stoi(v);
            else if (value("--warmup", v)) o.warmup = std::stoi(v);
            else if (value("--scale", v)) o.params.scale = std::stod(v);
            else if (value("--far", v)) o.params.farOffset = std::stod(v);
            else if (value("--sample-every", v)) o.sampleEvery = std::stoi(v);
            else if (value("--out", v)) o.out = v;
            else if (value("--export-scenes", v)) o.exportDir = v;
            else if (value("--affinity", v)) o.affinity = std::stoull(v, nullptr, 16);
            else if (value("--set", v)) {
                const auto dot = v.find('.');
                const auto eq = v.find('=');
                if (dot == std::string::npos || eq == std::string::npos || eq < dot) {
                    std::cerr << "--set expects engine.key=value, got " << v << "\n";
                    return false;
                }
                o.engineOptions[v.substr(0, dot)][v.substr(dot + 1, eq - dot - 1)] = v.substr(eq + 1);
            } else {
                std::cerr << "Unknown option: " << a << " (--help lists them)\n";
                return false;
            }
        } catch (const std::exception&) {
            std::cerr << "Invalid value in " << a << "\n";
            return false;
        }
    }
    if (o.threads.empty()) {
        o.threads = {1, std::min(8, logicalCpuCount())};
        if (o.threads[1] == 1) o.threads.pop_back();
    }
    if (o.repeat < 1 || o.sampleEvery < 1 || o.warmup < 0 || o.params.scale <= 0.0) {
        std::cerr << "--repeat and --sample-every must be >= 1, --warmup >= 0, --scale > 0\n";
        return false;
    }
    for (int t : o.threads) {
        if (t < 1 || t > 256) {
            std::cerr << "Thread counts must be in [1, 256]\n";
            return false;
        }
    }
    return true;
}

FrameStats frameStats(std::vector<double> ms, int warmup) {
    FrameStats s;
    for (double m : ms) s.totalMs += m;
    if (static_cast<int>(ms.size()) > warmup) ms.erase(ms.begin(), ms.begin() + warmup);
    if (ms.empty()) return s;
    double sum = 0.0;
    for (double m : ms) sum += m;
    s.meanMs = sum / static_cast<double>(ms.size());
    std::sort(ms.begin(), ms.end());
    s.medianMs = ms[ms.size() / 2];
    s.p95Ms = ms[std::min(ms.size() - 1, static_cast<size_t>(std::ceil(0.95 * static_cast<double>(ms.size()))) - 1)];
    s.maxMs = ms.back();
    return s;
}

double msSince(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

bool runOnce(Backend& backend, const Scene& scene, const JointAnchors& anchors, int threads, const Options& o,
             RunResult& r, std::string& error) {
    const uint64_t mem0 = privateBytes();
    auto t0 = Clock::now();
    if (!backend.build(scene, threads, error)) return false;
    r.setupMs = msSince(t0);
    std::vector<BodyState> states;

    if (!scene.rays.empty()) {
        r.rays = true;
        backend.step(scene.dt); // let every engine build its acceleration structures
        r.memoryMB = static_cast<double>(privateBytes() - std::min(privateBytes(), mem0)) / (1024.0 * 1024.0);
        double best = 0.0;
        for (int k = 0; k < std::max(1, scene.rayRepeats); ++k) {
            t0 = Clock::now();
            const RayStats stats = backend.castRays(scene.rays);
            const double ms = msSince(t0);
            if (k == 0 || ms < best) best = ms;
            if (k == 0) r.rayStats = stats;
        }
        r.rayPassMs = best;
        r.mraysPerSecond = static_cast<double>(scene.rays.size()) / (best * 1e-3) * 1e-6;
        backend.readBodies(states);
        r.final = evaluateQuality(scene, anchors, states);
        r.peaks = r.final;
        backend.clear();
        return true;
    }

    std::vector<double> frameMs;
    frameMs.reserve(static_cast<size_t>(scene.frames));
    for (int f = 0; f < scene.frames; ++f) {
        t0 = Clock::now();
        backend.step(scene.dt);
        frameMs.push_back(msSince(t0));
        if ((f + 1) % o.sampleEvery == 0 || f + 1 == scene.frames) {
            backend.readBodies(states);
            accumulatePeaks(r.peaks, evaluateQuality(scene, anchors, states));
        }
    }
    r.memoryMB = static_cast<double>(privateBytes() - std::min(privateBytes(), mem0)) / (1024.0 * 1024.0);
    r.frames = frameStats(std::move(frameMs), o.warmup);
    backend.readBodies(states);
    r.final = evaluateQuality(scene, anchors, states);
    backend.clear();
    return true;
}

std::string fmt(double v, int precision = 2) {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(precision) << v;
    return ss.str();
}

std::string hex(uint64_t v) {
    std::ostringstream ss;
    ss << "0x" << std::hex << std::setw(16) << std::setfill('0') << v;
    return ss.str();
}

std::string jsonString(const std::string& s) {
    std::string r = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') r += '\\';
        if (c == '\n') {
            r += "\\n";
            continue;
        }
        r += c;
    }
    return r + "\"";
}

struct Summary {
    RunResult median; // run with the median total (or ray pass) time
    double bestMs = 0.0;
    bool sameHash = true;          // every repeat ended in the same state
    bool sameAcrossThreads = true; // and so did every thread count of this engine
};

double runTime(const RunResult& r) { return r.rays ? r.rayPassMs : r.frames.totalMs; }

Summary summarize(std::vector<RunResult> runs) {
    Summary s;
    s.sameHash = std::all_of(runs.begin(), runs.end(),
                             [&](const RunResult& r) { return r.final.stateHash == runs.front().final.stateHash; });
    std::sort(runs.begin(), runs.end(), [](const RunResult& a, const RunResult& b) { return runTime(a) < runTime(b); });
    s.bestMs = runTime(runs.front());
    s.median = runs[runs.size() / 2];
    return s;
}

void printSceneTable(const Scene& scene, const std::vector<Summary>& rows) {
    std::cout << "\n== " << scene.name << " — " << scene.description << "\n";
    if (rows.empty()) return;
    const bool rays = rows.front().median.rays;
    const bool joints = !scene.joints.empty();
    const auto& c = scene.checks;
    std::map<int, double> cyphysTime;
    for (const auto& s : rows) {
        if (s.median.engine == "cyphys") cyphysTime[s.median.threads] = runTime(s.median);
    }
    std::ostringstream h;
    h << std::left << std::setw(10) << "engine" << std::right << std::setw(4) << "thr";
    if (rays) {
        h << std::setw(11) << "pass ms" << std::setw(10) << "Mrays/s" << std::setw(10) << "hits" << std::setw(16) << "dist sum cm";
    } else {
        h << std::setw(11) << "total ms" << std::setw(9) << "med ms" << std::setw(9) << "p95 ms" << std::setw(9) << "max ms";
    }
    h << std::setw(9) << "vs cyp" << std::setw(10) << "setup ms" << std::setw(9) << "mem MB";
    if (!rays) {
        if (c.flatGround || c.terrain) h << std::setw(10) << "pen max" << std::setw(7) << "fell";
        if (joints) h << std::setw(10) << "jnt mean" << std::setw(10) << "jnt max";
        if (c.trackedBody >= 0) h << std::setw(9) << "drift";
        if (c.displacedThreshold > 0.0) h << std::setw(8) << "moved";
        if (c.ccdWall) h << std::setw(9) << "tunnel";
        if (c.settles) h << std::setw(10) << "v mean" << std::setw(8) << "asleep";
        h << std::setw(6) << "NaN";
    }
    h << std::setw(6) << "det" << std::setw(6) << "xthr";
    std::cout << h.str() << "\n" << std::string(h.str().size(), '-') << "\n";
    for (const auto& s : rows) {
        const auto& r = s.median;
        std::ostringstream l;
        l << std::left << std::setw(10) << r.engine << std::right << std::setw(4) << r.threads;
        if (rays) {
            l << std::setw(11) << fmt(r.rayPassMs) << std::setw(10) << fmt(r.mraysPerSecond) << std::setw(10)
              << r.rayStats.hits << std::setw(16) << fmt(r.rayStats.distanceSum, 0);
        } else {
            l << std::setw(11) << fmt(r.frames.totalMs, 1) << std::setw(9) << fmt(r.frames.medianMs, 3) << std::setw(9)
              << fmt(r.frames.p95Ms, 3) << std::setw(9) << fmt(r.frames.maxMs, 3);
        }
        const auto it = cyphysTime.find(r.threads);
        l << std::setw(9) << (it != cyphysTime.end() && it->second > 0.0 ? fmt(runTime(r) / it->second) + "x" : "-");
        l << std::setw(10) << fmt(r.setupMs, 1) << std::setw(9) << fmt(r.memoryMB, 1);
        if (!rays) {
            if (c.flatGround || c.terrain) l << std::setw(10) << fmt(r.peaks.penetrationMax) << std::setw(7) << r.final.fellThrough;
            if (joints) l << std::setw(10) << fmt(r.peaks.jointErrorMean, 3) << std::setw(10) << fmt(r.peaks.jointErrorMax);
            if (c.trackedBody >= 0) l << std::setw(9) << fmt(r.final.trackedDrift);
            if (c.displacedThreshold > 0.0) l << std::setw(8) << r.final.displaced;
            if (c.ccdWall) l << std::setw(9) << r.final.tunneled;
            if (c.settles) l << std::setw(10) << fmt(r.final.speedMean) << std::setw(8) << r.final.sleeping;
            l << std::setw(6) << r.peaks.nonFinite;
        }
        l << std::setw(6) << (s.sameHash ? "yes" : "no") << std::setw(6) << (s.sameAcrossThreads ? "yes" : "no");
        std::cout << l.str() << "\n";
    }
    for (const auto& s : rows) {
        const auto& r = s.median;
        if (r.phases.empty()) continue;
        const double frames = rays ? 1.0 : static_cast<double>(std::max(1, scene.frames));
        std::cout << "  " << r.engine << " phases, " << r.threads << " thread(s), ms per frame (main = thread calling "
                  << "step, all = every thread; inclusive):\n";
        for (const auto& p : r.phases) {
            if (p.allMs / frames < 0.001) continue;
            std::cout << "    " << std::left << std::setw(30) << p.name << std::right << std::setw(10)
                      << fmt(p.mainMs / frames, 3) << std::setw(10) << fmt(p.allMs / frames, 3) << std::setw(12)
                      << fmt(static_cast<double>(p.calls) / frames, 1) << " calls\n";
        }
    }
}

void writeQualityJson(std::ostream& out, const Quality& q) {
    out << "{\"dynamicBodies\": " << q.dynamicBodies << ", \"nonFinite\": " << q.nonFinite
        << ", \"penetrationMax\": " << q.penetrationMax << ", \"penetrationMean\": " << q.penetrationMean
        << ", \"fellThrough\": " << q.fellThrough << ", \"speedMean\": " << q.speedMean << ", \"speedMax\": " << q.speedMax
        << ", \"sleeping\": " << q.sleeping << ", \"trackedDrift\": " << q.trackedDrift << ", \"displaced\": " << q.displaced
        << ", \"jointErrorMean\": " << q.jointErrorMean << ", \"jointErrorMax\": " << q.jointErrorMax
        << ", \"tunneled\": " << q.tunneled << ", \"stateHash\": \"" << hex(q.stateHash) << "\"}";
}

void writeRunJson(std::ostream& out, const RunResult& r) {
    out << "{\"engine\": " << jsonString(r.engine) << ", \"scene\": " << jsonString(r.scene) << ", \"threads\": " << r.threads
        << ", \"repeat\": " << r.repeat << ", \"setupMs\": " << r.setupMs << ", \"memoryMB\": " << r.memoryMB;
    if (r.rays) {
        out << ", \"rayPassMs\": " << r.rayPassMs << ", \"mraysPerSecond\": " << r.mraysPerSecond
            << ", \"rayHits\": " << r.rayStats.hits << ", \"rayDistanceSum\": " << r.rayStats.distanceSum;
    } else {
        out << ", \"totalMs\": " << r.frames.totalMs << ", \"meanMs\": " << r.frames.meanMs << ", \"medianMs\": "
            << r.frames.medianMs << ", \"p95Ms\": " << r.frames.p95Ms << ", \"maxMs\": " << r.frames.maxMs;
    }
    out << ", \"final\": ";
    writeQualityJson(out, r.final);
    out << ", \"peaks\": ";
    writeQualityJson(out, r.peaks);
    out << "}";
}

std::string timestamp() {
    const std::time_t t = std::time(nullptr);
    std::tm tm{};
#if defined(_WIN32)
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%S", &tm);
    return buf;
}

} // namespace

int main(int argc, char** argv) {
    Options o;
    if (!parseArgs(argc, argv, o)) return 2;

    if (o.list) {
        std::cout << "Scenes:\n";
        for (const auto& e : sceneRegistry()) std::cout << "  " << std::left << std::setw(16) << e.name << e.summary << "\n";
        std::cout << "Engines:\n";
        for (const auto& f : backendRegistry()) std::cout << "  " << f.name << "\n";
        return 0;
    }

    std::vector<const SceneEntry*> scenes;
    if (o.scenes.empty() || (o.scenes.size() == 1 && o.scenes[0] == "all")) {
        for (const auto& e : sceneRegistry()) scenes.push_back(&e);
    } else {
        for (const auto& name : o.scenes) {
            const auto* e = findScene(name);
            if (!e) {
                std::cerr << "Unknown scene: " << name << " (--list shows them)\n";
                return 2;
            }
            scenes.push_back(e);
        }
    }

    if (!o.exportDir.empty()) {
        std::filesystem::create_directories(o.exportDir);
        for (const auto* e : scenes) {
            const auto path = std::filesystem::path(o.exportDir) / (e->name + ".json");
            std::ofstream f(path, std::ios::binary);
            writeSceneJson(f, e->make(o.params));
            std::cout << "Wrote " << path.string() << "\n";
        }
        return 0;
    }

    std::vector<const BackendFactory*> factories;
    for (const auto& f : backendRegistry()) {
        if (o.engines.empty() || std::find(o.engines.begin(), o.engines.end(), f.name) != o.engines.end()) {
            factories.push_back(&f);
        }
    }
    for (const auto& name : o.engines) {
        if (std::none_of(factories.begin(), factories.end(), [&](const BackendFactory* f) { return f->name == name; })) {
            std::cerr << "Engine not built: " << name << " (--list shows them)\n";
            return 2;
        }
    }
    for (const auto& [engine, opts] : o.engineOptions) {
        (void)opts;
        if (std::none_of(factories.begin(), factories.end(), [&](const BackendFactory* f) { return f->name == engine; })) {
            std::cerr << "--set names an engine that does not run: " << engine << "\n";
            return 2;
        }
    }

    std::string error;
    if (o.profile && !Profiler::available()) {
        Profiler p;
        (void)p.start(error);
        std::cerr << error << "\n";
        return 2;
    }
    Profiler profiler;
    if (o.affinity && !setAffinityMask(o.affinity, error)) std::cerr << "Warning: " << error << "\n";
    if (o.highPriority && !setHighPriority(error)) std::cerr << "Warning: " << error << "\n";

    std::vector<std::unique_ptr<Backend>> backends;
    for (const auto* f : factories) {
        auto it = o.engineOptions.find(f->name);
        auto b = f->make(it != o.engineOptions.end() ? it->second : EngineOptions{}, error);
        if (!b) {
            std::cerr << f->name << ": " << error << "\n";
            return 2;
        }
        backends.push_back(std::move(b));
    }

    std::cout << "cyphys_compare — " << cpuName() << ", " << logicalCpuCount() << " logical CPUs, " << osName() << ", "
              << compilerName() << "\n";
    for (const auto& b : backends) std::cout << "  " << b->name() << ": " << b->description() << " | " << b->settings() << "\n";
    std::cout << "Columns: times in ms; pen max = deepest point below the ground/terrain (cm, worst sample); jnt = "
                 "joint anchor separation (cm, worst sample); drift = top body displacement (cm); moved = bodies "
                 "displaced > threshold; v mean = mean speed at the end (cm/s); det = same final state in every "
                 "repeat; xthr = same final state for every thread count; vs cyp = time / Cyphys time.\n";

    const bool progress = COMPARE_ISATTY(2) != 0;
    std::vector<RunResult> allRuns;
    std::vector<std::pair<const Scene*, std::vector<Summary>>> tables;
    std::vector<Scene> builtScenes;
    builtScenes.reserve(scenes.size());
    for (const auto* entry : scenes) {
        builtScenes.push_back(entry->make(o.params));
        const Scene& scene = builtScenes.back();
        const JointAnchors anchors = computeJointAnchors(scene);
        std::vector<Summary> rows;
        for (auto& backend : backends) {
            for (int threads : o.threads) {
                std::vector<RunResult> runs;
                for (int rep = 0; rep < o.repeat; ++rep) {
                    RunResult r;
                    r.engine = backend->name();
                    r.scene = scene.name;
                    r.threads = threads;
                    r.repeat = rep;
                    if (progress) std::cerr << "\r  " << scene.name << " / " << r.engine << " / " << threads << "T / run " << (rep + 1)
                              << "    " << std::flush;
                    const bool profileRun = o.profile && rep == 0 && backend->name() == "cyphys";
                    if (profileRun && !profiler.start(error)) std::cerr << "profile: " << error << "\n";
                    const bool ok = runOnce(*backend, scene, anchors, threads, o, r, error);
                    if (profileRun) {
                        std::string warning;
                        r.phases = profiler.stop(warning);
                        if (!warning.empty()) std::cerr << warning << "\n";
                    }
                    if (!ok) {
                        std::cerr << "\n  " << r.engine << " cannot run " << scene.name << ": " << error << "\n";
                        break;
                    }
                    runs.push_back(r);
                    allRuns.push_back(r);
                }
                if (!runs.empty()) rows.push_back(summarize(runs));
            }
        }
        if (progress) std::cerr << "\r" << std::string(70, ' ') << "\r";
        for (auto& row : rows) {
            row.sameAcrossThreads = row.sameHash;
            for (const auto& other : rows) {
                if (other.median.engine == row.median.engine &&
                    (!other.sameHash || other.median.final.stateHash != row.median.final.stateHash)) {
                    row.sameAcrossThreads = false;
                }
            }
        }
        printSceneTable(scene, rows);
        std::cout << std::flush;
        tables.emplace_back(&scene, std::move(rows));
    }

    if (!o.out.empty()) {
        const std::filesystem::path base(o.out);
        if (base.has_parent_path()) std::filesystem::create_directories(base.parent_path());
        std::ofstream json(base.string() + ".json", std::ios::binary);
        json << std::setprecision(10);
        json << "{\n  \"format\": \"cyphys-compare-results\",\n  \"version\": 1,\n  \"date\": " << jsonString(timestamp())
             << ",\n  \"system\": {\"cpu\": " << jsonString(cpuName()) << ", \"logicalCpus\": " << logicalCpuCount()
             << ", \"os\": " << jsonString(osName()) << ", \"compiler\": " << jsonString(compilerName())
             << ", \"affinity\": \"" << hex(o.affinity) << "\", \"highPriority\": " << (o.highPriority ? "true" : "false")
             << "},\n  \"options\": {\"repeat\": " << o.repeat << ", \"warmup\": " << o.warmup << ", \"scale\": " << o.params.scale
             << ", \"far\": " << o.params.farOffset << ", \"sampleEvery\": " << o.sampleEvery << "},\n  \"engines\": [";
        for (size_t i = 0; i < backends.size(); ++i) {
            json << (i ? ",\n    " : "\n    ") << "{\"name\": " << jsonString(backends[i]->name())
                 << ", \"description\": " << jsonString(backends[i]->description())
                 << ", \"settings\": " << jsonString(backends[i]->settings()) << "}";
        }
        json << "\n  ],\n  \"scenes\": [";
        for (size_t i = 0; i < builtScenes.size(); ++i) {
            const auto& s = builtScenes[i];
            json << (i ? ",\n    " : "\n    ") << "{\"name\": " << jsonString(s.name) << ", \"description\": "
                 << jsonString(s.description) << ", \"bodies\": " << s.bodies.size() << ", \"joints\": " << s.joints.size()
                 << ", \"rays\": " << s.rays.size() << ", \"frames\": " << s.frames << ", \"dt\": " << s.dt << "}";
        }
        json << "\n  ],\n  \"summary\": [";
        bool first = true;
        for (const auto& [scene, rows] : tables) {
            (void)scene;
            for (const auto& s : rows) {
                json << (first ? "\n    " : ",\n    ") << "{\"bestMs\": " << s.bestMs << ", \"deterministic\": "
                     << (s.sameHash ? "true" : "false") << ", \"deterministicAcrossThreads\": "
                     << (s.sameAcrossThreads ? "true" : "false") << ", \"median\": ";
                writeRunJson(json, s.median);
                json << "}";
                first = false;
            }
        }
        json << "\n  ],\n  \"runs\": [";
        for (size_t i = 0; i < allRuns.size(); ++i) {
            json << (i ? ",\n    " : "\n    ");
            writeRunJson(json, allRuns[i]);
        }
        json << "\n  ]\n}\n";

        std::ofstream csv(base.string() + ".csv", std::ios::binary);
        csv << std::setprecision(10);
        csv << "scene,engine,threads,time_ms,best_ms,median_frame_ms,p95_frame_ms,max_frame_ms,setup_ms,memory_mb,"
               "mrays_per_s,ray_hits,penetration_max_cm,fell_through,joint_error_mean_cm,joint_error_max_cm,"
               "tracked_drift_cm,displaced,tunneled,speed_mean_cm_s,sleeping,non_finite,deterministic,deterministic_across_threads\n";
        for (const auto& [scene, rows] : tables) {
            (void)scene;
            for (const auto& s : rows) {
                const auto& r = s.median;
                csv << r.scene << "," << r.engine << "," << r.threads << "," << runTime(r) << "," << s.bestMs << ","
                    << r.frames.medianMs << "," << r.frames.p95Ms << "," << r.frames.maxMs << "," << r.setupMs << ","
                    << r.memoryMB << "," << r.mraysPerSecond << "," << r.rayStats.hits << "," << r.peaks.penetrationMax << ","
                    << r.final.fellThrough << "," << r.peaks.jointErrorMean << "," << r.peaks.jointErrorMax << ","
                    << r.final.trackedDrift << "," << r.final.displaced << "," << r.final.tunneled << ","
                    << r.final.speedMean << "," << r.final.sleeping << "," << r.peaks.nonFinite << ","
                    << (s.sameHash ? 1 : 0) << "," << (s.sameAcrossThreads ? 1 : 0) << "\n";
            }
        }
        std::cout << "\nWrote " << base.string() << ".json and .csv\n";
    }
    return 0;
}
