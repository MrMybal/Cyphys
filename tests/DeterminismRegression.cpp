#include "cyphys/collision/Primitives.h"
#include "cyphys/core/JobSystem.h"
#include "cyphys/world/PhysicsWorld.h"

#include <cstdint>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] DeterminismRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

struct RunHashes {
    uint64_t h100 = 0;
    uint64_t h500 = 0;
    uint64_t h1000 = 0;
};

RunHashes runDeterminismScene(cyphys::IJobSystem* jobSystem) {
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = jobSystem;
    cfg.solver.substeps = 3;
    cfg.solver.velocityIterations = 6;
    cyphys::PhysicsWorld world(cfg);

    auto floorShape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{60.0f, 1.0f, 60.0f});
    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = floorShape;
    floorDesc.transform.position = {0.0, -1.0, 0.0};
    (void)world.createBody(floorDesc);

    auto boxShape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.4f, 0.4f, 0.4f});
    auto sphereShape = std::make_shared<cyphys::SphereShape>(0.4f);
    auto capsuleShape = std::make_shared<cyphys::CapsuleShape>(0.3f, 0.35f);

    // 8 separate dynamic clusters (8 independent islands + inter-body collisions) = 48 bodies
    for (int cluster = 0; cluster < 8; ++cluster) {
        const double baseX = static_cast<double>(cluster - 4) * 6.0;
        for (int k = 0; k < 6; ++k) {
            cyphys::BodyDesc bd;
            bd.motionType = cyphys::MotionType::Dynamic;
            if (k % 3 == 0) bd.shape = boxShape;
            else if (k % 3 == 1) bd.shape = sphereShape;
            else bd.shape = capsuleShape;

            bd.transform.position = {
                baseX + static_cast<double>((k % 2) * 0.15 - 0.075),
                1.0 + static_cast<double>(k) * 1.1,
                static_cast<double>(((cluster + k) % 3) - 1) * 0.1,
            };
            bd.transform.rotation = cyphys::Quat::fromEulerXYZ(0.1f * k, 0.2f * cluster, 0.05f * k);
            bd.linearVelocity = {0.2f * static_cast<float>((k % 3) - 1), 0.0f, -0.15f * static_cast<float>(cluster % 2)};
            bd.material.friction = 0.55f;
            bd.material.restitution = (k % 3 == 1) ? 0.35f : 0.05f;
            (void)world.createBody(bd);
        }
    }

    RunHashes hashes{};
    for (int frame = 1; frame <= 1000; ++frame) {
        world.step(1.0f / 60.0f);
        if (frame == 100) hashes.h100 = world.stateHash64();
        if (frame == 500) hashes.h500 = world.stateHash64();
        if (frame == 1000) hashes.h1000 = world.stateHash64();
    }
    return hashes;
}

} // namespace

int main() {
    cyphys::SerialJobSystem serial;
    cyphys::WorkStealingJobSystem pool4(4);
    cyphys::WorkStealingJobSystem pool8(8);

    const RunHashes r1a = runDeterminismScene(&serial);
    const RunHashes r1b = runDeterminismScene(&serial);
    const RunHashes r4 = runDeterminismScene(&pool4);
    const RunHashes r8 = runDeterminismScene(&pool8);

    // Replay determinism (1T vs 1T)
    CHECK(r1a.h100 == r1b.h100);
    CHECK(r1a.h500 == r1b.h500);
    CHECK(r1a.h1000 == r1b.h1000);

    // Bit-exact multi-thread determinism: 1 thread == 4 threads == 8 threads over 1000 frames!
    CHECK(r1a.h100 == r4.h100);
    CHECK(r1a.h500 == r4.h500);
    CHECK(r1a.h1000 == r4.h1000);

    CHECK(r1a.h100 == r8.h100);
    CHECK(r1a.h500 == r8.h500);
    CHECK(r1a.h1000 == r8.h1000);

    if (gFailures == 0) {
        std::cout << "[PASS] DeterminismRegression (1T == 4T == 8T bit-exact over 1000 frames, hash=0x"
                  << std::hex << r1a.h1000 << std::dec << ")\n";
        return 0;
    }
    std::cerr << "  1T: 0x" << std::hex << r1a.h1000
              << " 4T: 0x" << r4.h1000
              << " 8T: 0x" << r8.h1000 << std::dec << "\n";
    return 1;
}
