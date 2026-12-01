#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/constraints/Joints.h"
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
uint64_t runJointScene(cyphys::IJobSystem* jobSystem) {
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = jobSystem;
    cfg.solver.substeps = 4;
    cfg.solver.velocityIterations = 6;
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
    return world.stateHash64();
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
