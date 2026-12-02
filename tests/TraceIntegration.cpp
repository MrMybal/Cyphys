#include "cyphys/Cyphys.h"
#include <CyInsightLib/Macros.hpp>
#if CYINSIGHTLIB_ENABLED
#include <CyInsightLib/Trace.hpp>
#endif

#include <barrier>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace {
uint64_t runScene() {
    cyphys::PhysicsWorldConfig config;
    config.workerThreads = 4;
    cyphys::PhysicsWorld world(config);
    cyphys::BodyDesc floor;
    floor.motionType = cyphys::MotionType::Static;
    floor.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{10000, 10000, 100});
    floor.transform.translation = {0, 0, -100};
    (void)world.createBody(floor);
    auto box = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{40, 40, 40});
    for (int i = 0; i < 80; ++i) {
        cyphys::BodyDesc body;
        body.shape = box;
        body.transform.translation = {double(i % 10) * 70, double(i / 10) * 70, 50};
        (void)world.createBody(body);
    }
    world.step(0.0f); // Rejected input is observable without changing simulation state.
    for (uint64_t frame = 0; frame < 4; ++frame) {
        CYI_FRAME_BEGIN(frame);
        world.step(1.0f / 60.0f);
        CYI_FRAME_END();
    }
    cyphys::RaycastHit hit;
    cyphys::QueryFilter filter;
    (void)world.queries().raycast({0, 0, 1000}, {0, 0, -1}, 2000, filter, hit);
    std::vector<uint8_t> bytes;
    if (!cyphys::cook::serializeShape(*box, bytes)) return 0;
    if (!cyphys::cook::deserializeShape(bytes)) return 0;
    return world.stateHash64();
}
#if CYINSIGHTLIB_ENABLED
struct Visitor final : cyi::TraceVisitor {
    std::unordered_map<uint64_t, std::string> names;
    std::unordered_set<std::string> scopes;
    std::unordered_set<uint32_t> workers;
    size_t frames = 0;
    size_t metrics = 0;
    size_t logs = 0;
    bool dependencyScope = false;
    void Site(const cyi::SiteInfo& site) override { names[site.id] = site.name; }
    void Event(const cyi::TraceEvent& event) override {
        if (event.kind == cyi::Kind::Scope) {
            const auto& name = names[event.site];
            scopes.insert(name);
            dependencyScope |= name.rfind("Cyphys/", 0) != 0;
            if (name == "Cyphys/Jobs/chunk") workers.insert(event.thread);
        }
        frames += event.kind == cyi::Kind::FrameEnd;
        metrics += event.kind == cyi::Kind::Value;
        logs += event.kind == cyi::Kind::Log;
    }
};
#endif
}

int main() {
    const auto reference = runScene(); // Library use without a session must remain valid.
    if (reference == 0) return 1;
#if CYINSIGHTLIB_ENABLED
    cyi::Session session;
    cyi::Config config;
    config.file = "cyphys-integration.cytrace";
    config.background_thread = false;
    config.events_per_thread = 32768;
    std::string error;
    if (!session.Start(config, error)) {
        std::cerr << error << '\n';
        return 2;
    }
    CYI_THREAD_NAME("Cyphys integration test");
    const auto traced = runScene(); // Worker pools have joined before Stop.
    {
        // Force participation of both producer threads, independently of OS scheduling speed.
        cyphys::WorkStealingJobSystem jobs(2);
        std::barrier rendezvous(2);
        jobs.parallelFor(2, 1, [&](size_t, size_t, size_t) { rendezvous.arrive_and_wait(); });
    }
    session.Pump();
    const auto live = session.Read();
    session.Stop();
    Visitor visitor;
    cyi::TraceSummary summary;
    if (!cyi::ReadTrace(config.file, visitor, summary, error, false)) {
        std::cerr << error << '\n';
        return 3;
    }
    for (const char* required : {"Cyphys/World/step", "Cyphys/World/broadPhase", "Cyphys/World/narrowPhase",
                                 "Cyphys/Solver/islands", "Cyphys/Queries/raycast",
                                 "Cyphys/Codec/serialize", "Cyphys/Codec/deserialize"}) {
        if (visitor.scopes.count(required) == 0) {
            std::cerr << "Missing scope: " << required << '\n';
            return 4;
        }
    }
    if (traced != reference || !summary.complete || summary.dropped != 0 || !live.error.empty()
        || live.latest_scopes.empty() || visitor.frames != 4 || visitor.metrics < 16 || visitor.logs == 0
        || visitor.workers.size() < 2 || visitor.dependencyScope) return 5;
    std::cout << "[PASS] Shared host session, worker scopes, live data, metrics, frames, readable trace and identical state\n";
#else
    int sideEffects = 0;
    CYI_SCOPE((++sideEffects, "disabled"));
    CYI_FRAME_BEGIN(++sideEffects);
    CYI_COUNTER_DEFINE(DisabledCounter, "disabled", "items");
    CYI_COUNTER_ADD(DisabledCounter, ++sideEffects);
    CYI_FRAME_END();
    if (sideEffects != 0) return 6;
    std::cout << "[PASS] Trace OFF: macros do not evaluate arguments; simulation runs without a runtime\n";
#endif
}
