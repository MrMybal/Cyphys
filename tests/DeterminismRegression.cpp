#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/constraints/Joints.h"
#include "cyphys/core/JobSystem.h"
#include "cyphys/world/PhysicsWorld.h"

#include <cmath>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <utility>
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

    auto floorShape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{6000.0f, 6000.0f, 100.0f});
    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = floorShape;
    floorDesc.transform.translation = {0.0, 0.0, -100.0};
    (void)world.createBody(floorDesc);

    auto boxShape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{40.0f, 40.0f, 40.0f});
    auto sphereShape = std::make_shared<cyphys::SphereShape>(40.0f);
    auto capsuleShape = std::make_shared<cyphys::CapsuleShape>(30.0f, 35.0f);

    // 8 separate dynamic clusters (8 independent islands + inter-body collisions) = 48 bodies
    for (int cluster = 0; cluster < 8; ++cluster) {
        const double baseY = static_cast<double>(cluster - 4) * 600.0;
        for (int k = 0; k < 6; ++k) {
            cyphys::BodyDesc bd;
            bd.motionType = cyphys::MotionType::Dynamic;
            if (k % 3 == 0) bd.shape = boxShape;
            else if (k % 3 == 1) bd.shape = sphereShape;
            else bd.shape = capsuleShape;

            bd.transform.translation = {
                static_cast<double>(((cluster + k) % 3) - 1) * 10.0,
                baseY + static_cast<double>((k % 2) * 15.0 - 7.5),
                100.0 + static_cast<double>(k) * 110.0,
            };
            bd.transform.rotation = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitX(), 0.05f * k)
                                  * cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitZ(), 0.2f * cluster)
                                  * cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitY(), 0.1f * k);
            bd.linearVelocity = {-15.0f * static_cast<float>(cluster % 2), 20.0f * static_cast<float>((k % 3) - 1), 0.0f};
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

// Joints (soft, warm-started, motors, limits), off-centre COM bodies, a kinematic platform and CCD bodies spread over
// several islands, stepped with a variable dt.
// parallelIslandMinConstraints = 1 sends every island with a contact or a joint through the coloured large-island solve.
/// maxJointGap: largest distance between the two anchors of a joint at the end (how well the joints hold).
uint64_t runJointScene(cyphys::IJobSystem* jobSystem, uint32_t parallelIslandMinConstraints = 128,
                       double* maxJointGap = nullptr) {
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = jobSystem;
    cfg.solver.substeps = 4;
    cfg.solver.velocityIterations = 6;
    cfg.solver.parallelIslandMinConstraints = parallelIslandMinConstraints;
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{6000.0f, 6000.0f, 100.0f});
    floorDesc.transform.translation = {0.0, 0.0, -100.0};
    (void)world.createBody(floorDesc);

    // Joint frames: the joint axis is the frame's local X; jointFrame takes it to world +Y (X->Y, Y->Z, Z->X).
    const cyskalyr::Quat jointFrame{0.5f, 0.5f, 0.5f, 0.5f};
    auto link = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{10.0f, 10.0f, 25.0f});
    std::vector<std::pair<cyphys::BodyId, cyphys::BodyId>> jointBodies;
    for (int chain = 0; chain < 4; ++chain) {
        cyphys::BodyDesc anchor;
        anchor.motionType = (chain % 2 == 0) ? cyphys::MotionType::Static : cyphys::MotionType::Kinematic;
        anchor.shape = link;
        anchor.transform.translation = {0.0, static_cast<double>(chain) * 400.0 - 600.0, 800.0};
        if (chain % 2 == 1) anchor.linearVelocity = {0.0f, 30.0f, 0.0f};
        cyphys::BodyId prev = world.createBody(anchor);
        for (int i = 1; i <= 6; ++i) {
            cyphys::BodyDesc bd;
            bd.shape = link;
            bd.transform.translation = {0.0, static_cast<double>(chain) * 400.0 - 600.0 + 5.0 * i, 800.0 - 60.0 * i};
            bd.angularVelocity = {0.3f * static_cast<float>(chain), 0.0f, 0.0f};
            const cyphys::BodyId cur = world.createBody(bd);
            cyphys::JointDesc jd;
            jd.type = (i % 3 == 0) ? cyphys::JointType::ConeTwist
                    : (i % 3 == 1) ? cyphys::JointType::Point : cyphys::JointType::Hinge;
            jd.bodyA = prev;
            jd.bodyB = cur;
            jd.localFrameA = cyskalyr::RigidTransform{{0.0f, 0.0f, -30.0f}, jointFrame};
            jd.localFrameB = cyskalyr::RigidTransform{{0.0f, 0.0f, 30.0f}, jointFrame};
            jd.enableLimits = true;
            jd.lowerLimit = -0.5f;
            jd.upperLimit = 0.7f;
            jd.enableMotor = (i == 2);
            jd.motorTargetVelocity = 2.0f;
            jd.maxMotorForceOrTorque = 5.0e4f;
            jd.enableAngularDrive = (i == 3);
            jd.targetRelativeRotation = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitZ(), 0.4f);
            jd.maxDriveTorque = 2.0e5f;
            (void)joints.createJoint(jd);
            jointBodies.emplace_back(prev, cur);
            prev = cur;
        }
    }

    // Off-centre compound bodies and fast CCD spheres.
    std::vector<cyphys::SubShape> children;
    children.push_back(cyphys::SubShape{std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{40.0f, 40.0f, 10.0f}), cyskalyr::RigidTransform::identity(), 0});
    children.push_back(cyphys::SubShape{std::make_shared<cyphys::SphereShape>(30.0f), cyskalyr::RigidTransform{{0.0f, 50.0f, 40.0f}, cyskalyr::Quat::identity()}, 1});
    auto compound = std::make_shared<cyphys::CompoundShape>(std::move(children));
    for (int k = 0; k < 6; ++k) {
        cyphys::BodyDesc bd;
        bd.shape = compound;
        bd.transform.translation = {600.0, static_cast<double>(k) * 150.0 - 400.0, 100.0 + 20.0 * k};
        bd.material.restitution = 0.4f;
        (void)world.createBody(bd);
        cyphys::BodyDesc ball;
        ball.shape = std::make_shared<cyphys::SphereShape>(10.0f);
        ball.transform.translation = {-600.0, static_cast<double>(k) * 150.0 - 400.0, 50.0};
        ball.linearVelocity = {300.0f, 2500.0f * static_cast<float>(k % 2 == 0 ? 1 : -1), 0.0f};
        ball.enableCcd = true;
        ball.material.restitution = 0.6f;
        (void)world.createBody(ball);
    }

    const float dts[] = {1.0f / 60.0f, 1.0f / 90.0f, 1.0f / 45.0f};
    for (int frame = 0; frame < 400; ++frame) {
        world.step(dts[frame % 3]);
    }
    if (maxJointGap != nullptr) {
        *maxJointGap = 0.0;
        for (const auto& [a, b] : jointBodies) {
            const cyskalyr::WorldRigidTransform ta = world.getBodyTransform(a);
            const cyskalyr::WorldRigidTransform tb = world.getBodyTransform(b);
            const cyskalyr::DVec3 pa = ta.translation + cyskalyr::DVec3(cyskalyr::rotate(ta.rotation, cyskalyr::Vec3{0.0f, 0.0f, -30.0f}));
            const cyskalyr::DVec3 pb = tb.translation + cyskalyr::DVec3(cyskalyr::rotate(tb.rotation, cyskalyr::Vec3{0.0f, 0.0f, 30.0f}));
            *maxJointGap = (std::max)(*maxJointGap, cyskalyr::length(pa - pb));
        }
    }
    return world.stateHash64();
}

struct PileResult {
    uint64_t hash = 0;
    double lowestZ = 0.0;
    bool finite = true;
};

// 480 mixed bodies dropped as one block: a single island of several hundred contacts, solved by the coloured
// large-island path (SolverSettings::parallelIslandMinConstraints), bouncy bodies included.
PileResult runPileScene(cyphys::IJobSystem* jobSystem, uint32_t parallelIslandMinConstraints) {
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = jobSystem;
    cfg.solver.parallelIslandMinConstraints = parallelIslandMinConstraints;
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{6000.0f, 6000.0f, 100.0f});
    floorDesc.transform.translation = {0.0, 0.0, -100.0};
    (void)world.createBody(floorDesc);

    auto boxShape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{20.0f, 20.0f, 20.0f});
    auto sphereShape = std::make_shared<cyphys::SphereShape>(20.0f);
    auto capsuleShape = std::make_shared<cyphys::CapsuleShape>(10.0f, 8.0f);
    std::vector<cyphys::BodyId> ids;
    for (int z = 0; z < 6; ++z) {
        for (int y = 0; y < 10; ++y) {
            for (int x = 0; x < 8; ++x) {
                const int k = x + 8 * (y + 10 * z);
                cyphys::BodyDesc bd;
                if (k % 3 == 0) bd.shape = boxShape;
                else if (k % 3 == 1) bd.shape = sphereShape;
                else bd.shape = capsuleShape;
                bd.transform.translation = {static_cast<double>(x) * 41.0 + 0.5 * static_cast<double>(z % 2),
                                            static_cast<double>(y) * 41.0, 25.0 + static_cast<double>(z) * 42.0};
                bd.transform.rotation = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitZ(), 0.1f * static_cast<float>(k % 7));
                bd.material.friction = 0.6f;
                bd.material.restitution = (k % 11 == 0) ? 0.4f : 0.0f;
                ids.push_back(world.createBody(bd));
            }
        }
    }
    for (int frame = 0; frame < 240; ++frame) {
        world.step(1.0f / 60.0f);
    }
    PileResult r;
    r.hash = world.stateHash64();
    r.lowestZ = 1.0e30;
    for (cyphys::BodyId id : ids) {
        const cyskalyr::WorldRigidTransform t = world.getBodyTransform(id);
        r.finite = r.finite && std::isfinite(t.translation.x) && std::isfinite(t.translation.y)
                   && std::isfinite(t.translation.z);
        r.lowestZ = (std::min)(r.lowestZ, t.translation.z);
    }
    return r;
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

    const uint64_t j1a = runJointScene(&serial);
    const uint64_t j1b = runJointScene(&serial);
    const uint64_t j4 = runJointScene(&pool4);
    const uint64_t j8 = runJointScene(&pool8);
    CHECK(j1a == j1b);
    CHECK(j1a == j4);
    CHECK(j1a == j8);

    // Every island through the coloured solve, joints coloured with the contacts.
    double gapColoured = 0.0;
    double gapSequential = 0.0;
    const uint64_t c1 = runJointScene(&serial, 1, &gapColoured);
    const uint64_t c4 = runJointScene(&pool4, 1);
    const uint64_t c8 = runJointScene(&pool8, 1);
    (void)runJointScene(&serial, 0, &gapSequential);
    CHECK(c1 == c4);
    CHECK(c1 == c8);
    CHECK(gapColoured < 5.0); // the joints still hold (cm)
    std::cout << "  joints: largest anchor gap " << gapColoured << " cm coloured, " << gapSequential << " cm sequential\n";

    // One large island: 1T == 4T == 8T, stable, and really solved by the coloured path (the sequential solve
    // applies the contacts in another order, so its final state differs).
    const PileResult p1 = runPileScene(&serial, 128);
    const PileResult p4 = runPileScene(&pool4, 128);
    const PileResult p8 = runPileScene(&pool8, 128);
    const PileResult pSeq = runPileScene(&serial, 0);
    CHECK(p1.hash == p4.hash);
    CHECK(p1.hash == p8.hash);
    CHECK(p1.hash != pSeq.hash);
    CHECK(p1.finite);
    CHECK(p1.lowestZ > 5.0); // centres of 20 cm shapes resting on the floor (z = 0)
    std::cout << "  pile: lowest centre " << p1.lowestZ << " cm (sequential " << pSeq.lowestZ << " cm)\n";

    if (gFailures == 0) {
        std::cout << "[PASS] DeterminismRegression (1T == 4T == 8T bit-exact over 1000 frames, hash=0x"
                  << std::hex << r1a.h1000 << ", coloured joints 0x" << c1 << ", pile 0x" << p1.hash << std::dec << ")\n";
        return 0;
    }
    std::cerr << "  1T: 0x" << std::hex << r1a.h1000
              << " 4T: 0x" << r4.h1000
              << " 8T: 0x" << r8.h1000 << std::dec << "\n";
    return 1;
}
