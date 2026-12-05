// Regression tests for the Dynamics fixes from the 2026-11 code audit.
#include "cyphys/Cyphys.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <memory>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] AuditDynamicsRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

using namespace cyphys;

constexpr float kDt = 1.0f / 60.0f;

// Joint frame whose local X (the primary joint axis) is world +Y, local Y is world +Z and local Z is world +X.
constexpr cyskalyr::Quat kJointFrameXToY{0.5f, 0.5f, 0.5f, 0.5f};

PhysicsWorldConfig serialConfig(const cyskalyr::Vec3& gravity = cyskalyr::Vec3{0.0f, 0.0f, -981.0f}) {
    PhysicsWorldConfig cfg;
    cfg.workerThreads = 1;
    cfg.gravity = gravity;
    return cfg;
}

BodyId addFloor(PhysicsWorld& world, float friction = 0.5f, float halfSize = 10000.0f) {
    BodyDesc d;
    d.motionType = MotionType::Static;
    d.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{halfSize, halfSize, 100.0f});
    d.transform.translation = {0.0, 0.0, -100.0};
    d.material.friction = friction;
    return world.createBody(d);
}

BodyDesc dynamicDesc(std::shared_ptr<const Shape> shape, const cyskalyr::DVec3& pos) {
    BodyDesc d;
    d.motionType = MotionType::Dynamic;
    d.shape = std::move(shape);
    d.transform.translation = pos;
    d.linearDamping = 0.0f;
    d.angularDamping = 0.0f;
    return d;
}

cyskalyr::DVec3 comOf(const PhysicsWorld& world, BodyId id) {
    const auto tf = world.getBodyTransform(id);
    return tf.translation + cyskalyr::DVec3(cyskalyr::rotate(tf.rotation, world.bodies().localCom[id.index]));
}

// ---------------------------------------------------------------------------------------------------------------
// 1. Restitution (Box2D v3 style post-solve pass)

struct BounceResult {
    float impact = 0.0f;
    float rebound = 0.0f;
};

BounceResult dropBall(float restitution) {
    PhysicsWorld world(serialConfig());
    addFloor(world);
    BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(25.0f), {0.0, 0.0, 225.0});
    d.material.restitution = restitution;
    d.allowSleep = false;
    const BodyId ball = world.createBody(d);

    BounceResult r{};
    float prevVz = 0.0f;
    for (int f = 0; f < 120; ++f) {
        world.step(kDt);
        const float vz = world.getBodyLinearVelocity(ball).z;
        if (prevVz < 0.0f && vz >= prevVz + 50.0f) {
            r.impact = -prevVz;
            r.rebound = vz;
            break;
        }
        prevVz = vz;
    }
    return r;
}

void testRestitution() {
    for (const float e : {0.8f, 0.5f}) {
        const BounceResult r = dropBall(e);
        std::printf("  restitution e=%.2f impact=%.3f rebound=%.3f ratio=%.3f\n", e, r.impact, r.rebound,
                    r.impact > 0.0f ? r.rebound / r.impact : 0.0f);
        CHECK(r.impact > 550.0f);
        CHECK(std::fabs(r.rebound - e * r.impact) < 0.1f * e * r.impact);
    }
    {
        const BounceResult r = dropBall(0.0f);
        std::printf("  restitution e=0 impact=%.3f rebound=%.3f\n", r.impact, r.rebound);
        CHECK(r.rebound < 30.0f);
    }
    // Speculative-only contact: approaching at 60 cm/s with a 1.5 cm gap does not touch this step -> no bounce,
    // and the approach velocity is preserved (no "invisible landing" by the relaxation iterations).
    {
        PhysicsWorld world(serialConfig(cyskalyr::Vec3::zero()));
        addFloor(world);
        BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(25.0f), {0.0, 0.0, 26.5});
        d.material.restitution = 0.8f;
        d.material.restitutionThreshold = 10.0f;
        d.linearVelocity = {0.0f, 0.0f, -60.0f};
        d.allowSleep = false;
        const BodyId ball = world.createBody(d);
        world.step(kDt);
        const float vz = world.getBodyLinearVelocity(ball).z;
        const double z = world.getBodyTransform(ball).translation.z;
        std::printf("  speculative: vz=%.4f z=%.4f\n", vz, z);
        CHECK(std::fabs(vz + 60.0f) < 2.0f);
        CHECK(std::fabs(z - (26.5 - 60.0 * kDt)) < 0.1);
        // It then touches and bounces normally.
        float maxVz = -100.0f;
        for (int f = 0; f < 30; ++f) {
            world.step(kDt);
            maxVz = std::fmax(maxVz, world.getBodyLinearVelocity(ball).z);
        }
        CHECK(maxVz > 40.0f && maxVz < 55.0f);
    }
}

// 1b. Speculative landing of a fast drop: the ball must reach the floor, not hover above it.
void testSpeculativeLanding() {
    PhysicsWorld world(serialConfig(cyskalyr::Vec3::zero()));
    addFloor(world);
    BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(25.0f), {0.0, 0.0, 26.8});
    d.linearVelocity = {0.0f, 0.0f, -50.0f};
    d.material.restitution = 0.0f;
    d.allowSleep = false;
    const BodyId ball = world.createBody(d);
    world.step(kDt);
    const float vz1 = world.getBodyLinearVelocity(ball).z;
    std::printf("  speculative landing: vz after 1 step=%.4f\n", vz1);
    CHECK(std::fabs(vz1 + 50.0f) < 2.0f);
    for (int f = 0; f < 10; ++f) world.step(kDt);
    const double z = world.getBodyTransform(ball).translation.z;
    CHECK(z < 25.15 && z > 24.0);
}

// ---------------------------------------------------------------------------------------------------------------
// 2. Center of mass

void freeFlight(std::shared_ptr<const Shape> shape, const char* label) {
    PhysicsWorld world(serialConfig());
    BodyDesc d = dynamicDesc(std::move(shape), {0.0, 0.0, 1000.0});
    d.linearVelocity = {0.0f, 100.0f, 500.0f};
    d.angularVelocity = {3.0f, 0.0f, 0.0f};
    d.allowSleep = false;
    const BodyId body = world.createBody(d);
    const cyskalyr::Vec3 com = world.bodies().localCom[body.index];
    std::printf("  %s: localCom=(%.3f, %.3f, %.3f)\n", label, com.x, com.y, com.z);
    CHECK(cyskalyr::length(com) > 50.0f);

    const cyskalyr::DVec3 c0 = comOf(world, body);
    const int frames = 60;
    for (int f = 0; f < frames; ++f) world.step(kDt);
    const double t = frames * static_cast<double>(kDt);
    // Symplectic Euler over n substeps: z = z0 + v0 t - g h^2 n (n + 1) / 2.
    const double n = frames * 4.0;
    const double h = static_cast<double>(kDt) / 4.0;
    const cyskalyr::DVec3 expected{c0.x, c0.y + 100.0 * t, c0.z + 500.0 * t - 981.0 * h * h * n * (n + 1.0) * 0.5};
    const cyskalyr::DVec3 c1 = comOf(world, body);
    const cyskalyr::Vec3 w = world.getBodyAngularVelocity(body);
    std::printf("  %s: COM error=%.5f cm, w=(%.4f, %.4f, %.4f)\n", label, cyskalyr::length(c1 - expected), w.x, w.y, w.z);
    CHECK(cyskalyr::length(c1 - expected) < 0.2);
    CHECK(std::fabs(w.x - 3.0f) < 1e-3f && std::fabs(w.y) < 1e-3f && std::fabs(w.z) < 1e-3f);
}

std::shared_ptr<const Shape> offsetCube(const cyskalyr::Vec3& offset, float half) {
    std::vector<cyskalyr::Vec3> pts;
    for (int i = 0; i < 8; ++i) {
        pts.push_back(offset + cyskalyr::Vec3{(i & 1) ? half : -half, (i & 2) ? half : -half, (i & 4) ? half : -half});
    }
    auto hull = cook::cookConvexHull(pts);
    return hull.value;
}

// A thin base plate carrying a block raised on top of it (overhanging by upperOffsetY). With the block
// overhanging the support edge the COM lies outside the footprint and the body must topple about that edge
// (until the block hits the floor at ~52 degrees); with a small offset it must stay upright.
bool toppleTest(float upperOffsetY) {
    PhysicsWorld world(serialConfig());
    addFloor(world, 0.8f);
    std::vector<SubShape> children;
    children.push_back(SubShape{std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 5.0f}), cyskalyr::RigidTransform{cyskalyr::Vec3::zero(), cyskalyr::Quat::identity()}, 0});
    children.push_back(SubShape{std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f}),
                                cyskalyr::RigidTransform{cyskalyr::Vec3{0.0f, upperOffsetY, 160.0f}, cyskalyr::Quat::identity()}, 1});
    auto compound = std::make_shared<CompoundShape>(std::move(children));
    BodyDesc d = dynamicDesc(compound, {0.0, 0.0, 5.0});
    const BodyId body = world.createBody(d);
    for (int f = 0; f < 120; ++f) world.step(kDt);
    const cyskalyr::Vec3 up = cyskalyr::rotate(world.getBodyTransform(body).rotation, cyskalyr::Vec3::unitZ());
    std::printf("  topple offset=%.2f: com.y=%.3f up=(%.3f, %.3f, %.3f)\n", upperOffsetY,
                world.bodies().localCom[body.index].y, up.x, up.y, up.z);
    return up.z < 0.7f && up.y > 0.5f;
}

void testCenterOfMass() {
    {
        std::vector<SubShape> children;
        children.push_back(SubShape{std::make_shared<SphereShape>(50.0f), cyskalyr::RigidTransform{cyskalyr::Vec3{0.0f, 100.0f, 0.0f}, cyskalyr::Quat::identity()}, 0});
        freeFlight(std::make_shared<CompoundShape>(std::move(children)), "compound");
    }
    auto hull = offsetCube(cyskalyr::Vec3{0.0f, 200.0f, 0.0f}, 40.0f);
    CHECK(hull != nullptr);
    if (hull) {
        freeFlight(hull, "hull");
    }
    CHECK(toppleTest(90.0f));   // COM beyond the support edge: must topple about it
    CHECK(!toppleTest(20.0f));  // COM inside the footprint: must stay upright
}

// ---------------------------------------------------------------------------------------------------------------
// 3. CCD

void testCcd() {
    {
        PhysicsWorld world(serialConfig());
        addFloor(world, 0.6f, 40000.0f);
        BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(25.0f), {0.0, -30000.0, 25.0});
        d.enableCcd = true;
        d.linearVelocity = {0.0f, 3000.0f, 0.0f};
        d.angularVelocity = {-120.0f, 0.0f, 0.0f}; // rolling without slipping
        d.allowSleep = false;
        const BodyId ball = world.createBody(d);
        float minSpeed = 1e9f;
        for (int f = 0; f < 60; ++f) {
            world.step(kDt);
            minSpeed = std::fmin(minSpeed, world.getBodyLinearVelocity(ball).y);
        }
        const auto pos = world.getBodyTransform(ball).translation;
        std::printf("  ccd rolling: min vy=%.3f y=%.2f z=%.3f\n", minSpeed, pos.y, pos.z);
        CHECK(minSpeed > 2800.0f);
        CHECK(pos.y > -30000.0 + 2800.0);
        CHECK(std::fabs(pos.z - 25.0) < 5.0);
    }
    {
        PhysicsWorld world(serialConfig(cyskalyr::Vec3::zero()));
        BodyDesc wall;
        wall.motionType = MotionType::Static;
        wall.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{200.0f, 1.0f, 200.0f}); // 2 cm thick
        wall.transform.translation = {0.0, 500.0, 0.0};
        (void)world.createBody(wall);
        BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.5f), {0.0, 0.0, 0.0}); // 1 cm bullet
        d.enableCcd = true;
        d.linearVelocity = {0.0f, 60000.0f, 0.0f};
        const BodyId bullet = world.createBody(d);
        bool passed = false;
        for (int f = 0; f < 20; ++f) {
            world.step(kDt);
            if (world.getBodyTransform(bullet).translation.y > 499.0) passed = true;
        }
        std::printf("  ccd bullet: y=%.4f vy=%.2f\n", world.getBodyTransform(bullet).translation.y,
                    world.getBodyLinearVelocity(bullet).y);
        CHECK(!passed);
    }
    {
        // A trigger volume and an excluded body in front of the wall must not hide the wall from the CCD cast.
        PhysicsWorld world(serialConfig(cyskalyr::Vec3::zero()));
        BodyDesc wall;
        wall.motionType = MotionType::Static;
        wall.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{200.0f, 1.0f, 200.0f});
        wall.transform.translation = {0.0, 500.0, 0.0};
        (void)world.createBody(wall);
        BodyDesc trigger;
        trigger.motionType = MotionType::Static;
        trigger.isTrigger = true;
        trigger.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{200.0f, 50.0f, 200.0f});
        trigger.transform.translation = {0.0, 200.0, 0.0};
        (void)world.createBody(trigger);
        BodyDesc ghost;
        ghost.motionType = MotionType::Static;
        ghost.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{200.0f, 20.0f, 200.0f});
        ghost.transform.translation = {0.0, 350.0, 0.0};
        const BodyId ghostId = world.createBody(ghost);
        BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.5f), {0.0, 0.0, 0.0});
        d.enableCcd = true;
        d.linearVelocity = {0.0f, 60000.0f, 0.0f};
        const BodyId bullet = world.createBody(d);
        world.addCollisionExclusion(bullet, ghostId);
        bool passed = false;
        bool stoppedEarly = false;
        for (int f = 0; f < 20; ++f) {
            world.step(kDt);
            const double y = world.getBodyTransform(bullet).translation.y;
            if (y > 499.0) passed = true;
            if (f == 19 && y < 450.0) stoppedEarly = true;
        }
        std::printf("  ccd bullet behind trigger/excluded: y=%.4f\n", world.getBodyTransform(bullet).translation.y);
        CHECK(!passed);
        CHECK(!stoppedEarly); // flew through the trigger and the excluded body, stopped by the wall
    }
}

// ---------------------------------------------------------------------------------------------------------------
// 4. Friction must vanish once the normal impulse is gone (no friction in the air)

void testFrictionInAir() {
    PhysicsWorld world(serialConfig());
    addFloor(world, 1.0f);
    BodyDesc d = dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f}), {0.0, 0.0, 50.0});
    d.material.friction = 1.0f;
    d.allowSleep = false;
    const BodyId box = world.createBody(d);
    for (int f = 0; f < 30; ++f) world.step(kDt);
    world.setBodyLinearVelocity(box, {0.0f, 300.0f, 0.0f});
    for (int f = 0; f < 3; ++f) world.step(kDt); // sliding: friction accumulates tangent impulse
    const float vy0 = world.getBodyLinearVelocity(box).y;
    world.setBodyLinearVelocity(box, {0.0f, vy0, 200.0f}); // jump
    world.setBodyAngularVelocity(box, cyskalyr::Vec3::zero());
    world.step(kDt);
    world.step(kDt);
    const float vy1 = world.getBodyLinearVelocity(box).y;
    std::printf("  friction in air: vy before=%.4f after=%.4f\n", vy0, vy1);
    CHECK(std::fabs(vy1 - vy0) < 0.1f);
}

// ---------------------------------------------------------------------------------------------------------------
// 5. Warm start with variable dt: a resting box must stay at rest when dt alternates.

void testVariableDtWarmStart() {
    // Few iterations: the stack relies on warm starting, so impulses computed for one substep length must be
    // rescaled when dt changes (otherwise the stack is kicked up whenever dt drops).
    PhysicsWorldConfig cfg = serialConfig();
    cfg.solver.velocityIterations = 1;
    cfg.solver.relaxationIterations = 1;
    PhysicsWorld world(cfg);
    addFloor(world);
    BodyId box;
    for (int k = 0; k < 8; ++k) {
        BodyDesc d = dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f}), {0.0, 0.0, 50.0 + k * 100.0});
        d.allowSleep = false;
        box = world.createBody(d);
    }
    for (int f = 0; f < 240; ++f) world.step(kDt);
    const double z0 = world.getBodyTransform(box).translation.z;
    float maxVz = 0.0f;
    double maxDz = 0.0;
    const float dts[] = {1.0f / 30.0f, 1.0f / 240.0f, 1.0f / 60.0f, 1.0f / 144.0f};
    for (int f = 0; f < 200; ++f) {
        world.step(dts[f % 4]);
        maxVz = std::fmax(maxVz, std::fabs(world.getBodyLinearVelocity(box).z));
        maxDz = std::fmax(maxDz, std::fabs(world.getBodyTransform(box).translation.z - z0));
    }
    std::printf("  variable dt: max|vz|=%.5f max|dz|=%.5f\n", maxVz, maxDz);
    CHECK(maxVz < 2.0f);
    CHECK(maxDz < 0.5);
}

// 5b. Warm-start cache: keeps every impulse whatever the contact count, evicts stale entries.
void testWarmTableGrowth() {
    BodyStorage storage(12000);
    BodyDesc floor;
    floor.motionType = MotionType::Static;
    floor.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{100.0f, 100.0f, 100.0f});
    const BodyId floorId = storage.allocate(floor);
    auto sphere = std::make_shared<SphereShape>(50.0f);
    constexpr uint32_t kBodies = 10000;
    std::vector<ContactManifold> manifolds;
    manifolds.reserve(kBodies);
    for (uint32_t i = 0; i < kBodies; ++i) {
        BodyDesc d = dynamicDesc(sphere, {0.0, static_cast<double>(i) * 200.0, 50.0});
        const BodyId id = storage.allocate(d);
        ContactManifold m;
        m.bodyA = floorId;
        m.bodyB = id;
        m.indexA = floorId.index;
        m.indexB = id.index;
        m.normal = cyskalyr::Vec3::unitZ();
        ContactPoint cp;
        cp.localPointA = cyskalyr::Vec3{0.0f, static_cast<float>(i) * 200.0f, 0.0f};
        cp.localPointB = cyskalyr::Vec3{0.0f, 0.0f, -50.0f};
        cp.separation = -0.1f;
        cp.featureId = 7;
        m.addPoint(cp);
        manifolds.push_back(m);
    }
    IslandBuilder builder;
    std::vector<Island> islands;
    const std::vector<std::pair<uint32_t, uint32_t>> noPairs;
    SerialJobSystem js;
    SolverSettings settings;
    TgsSoftSolver solver;
    const size_t initialCapacity = solver.warmStartCapacity();
    for (uint64_t stepIndex = 1; stepIndex <= 3; ++stepIndex) {
        const size_t count = builder.build(storage, manifolds, noPairs, islands);
        solver.solveIslands(storage, manifolds, islands, count, cyskalyr::Vec3{0.0f, 0.0f, -981.0f}, kDt, stepIndex, settings, js);
    }
    std::printf("  warm cache: entries=%zu capacity %zu -> %zu\n", solver.warmStartEntryCount(), initialCapacity,
                solver.warmStartCapacity());
    CHECK(solver.warmStartEntryCount() == kBodies);
    CHECK(solver.warmStartCapacity() >= kBodies);
    // Warm-started impulses are found again (resting sphere: impulse ~ m g h per substep).
    const float expected = (1.0f / storage.invMass[manifolds[0].indexB]) * 981.0f * kDt / 4.0f;
    CHECK(std::fabs(manifolds[0].points[0].normalImpulse - expected) < 0.25f * expected);

    // Only 10 contacts remain: at the next eviction step (multiple of 32) the 9990 stale entries are reclaimed.
    manifolds.resize(10);
    const size_t count = builder.build(storage, manifolds, noPairs, islands);
    solver.solveIslands(storage, manifolds, islands, count, cyskalyr::Vec3{0.0f, 0.0f, -981.0f}, kDt, 64, settings, js);
    std::printf("  warm cache after eviction: entries=%zu\n", solver.warmStartEntryCount());
    CHECK(solver.warmStartEntryCount() == 10);
}

// ---------------------------------------------------------------------------------------------------------------
// 6. Motor / drive torque limits (delivered impulse per step <= limit * dt)

struct DriveRig {
    PhysicsWorld world{serialConfig(cyskalyr::Vec3::zero())};
    JointManager joints{world};
    BodyId anchor;
    BodyId body;
};

void setupRig(DriveRig& rig) {
    BodyDesc a;
    a.motionType = MotionType::Static;
    a.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{10.0f, 10.0f, 10.0f});
    a.transform.translation = {0.0, 0.0, 0.0};
    rig.anchor = rig.world.createBody(a);
    BodyDesc b = dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f}), {0.0, 0.0, 200.0});
    b.massOverride = 1.0f; // I = 1e4/6 kg.cm^2 about every axis
    b.allowSleep = false;
    rig.body = rig.world.createBody(b);
}

void testMotorLimits() {
    const float inertia = 1.0e4f / 6.0f;
    // ConeTwist angular drive
    {
        DriveRig rig;
        setupRig(rig);
        JointDesc jd;
        jd.type = JointType::ConeTwist;
        jd.bodyA = rig.anchor;
        jd.bodyB = rig.body;
        jd.localFrameA = cyskalyr::RigidTransform{cyskalyr::Vec3{0.0f, 0.0f, 200.0f}, kJointFrameXToY};
        jd.localFrameB = cyskalyr::RigidTransform{cyskalyr::Vec3::zero(), kJointFrameXToY}; // anchor at B's COM: the point constraint applies no torque
        jd.twistLowerLimit = -3.0f;
        jd.twistUpperLimit = 3.0f;
        jd.swingLimitY = 1.5f;
        jd.swingLimitZ = 1.5f;
        jd.enableAngularDrive = true;
        jd.targetRelativeRotation = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitX(), 1.0f);
        jd.driveStiffness = 1.0e9f;
        jd.driveDamping = 0.0f;
        jd.maxDriveTorque = 2.0e4f;
        (void)rig.joints.createJoint(jd);
        float maxDeltaL = 0.0f;
        float firstDeltaL = 0.0f;
        cyskalyr::Vec3 prevW = cyskalyr::Vec3::zero();
        for (int f = 0; f < 10; ++f) {
            rig.world.step(kDt);
            const cyskalyr::Vec3 w = rig.world.getBodyAngularVelocity(rig.body);
            const float dL = cyskalyr::length(w - prevW) * inertia;
            if (f == 0) firstDeltaL = dL;
            maxDeltaL = std::fmax(maxDeltaL, dL);
            prevW = w;
        }
        const float limit = 2.0e4f * kDt;
        std::printf("  conetwist drive: first dL=%.5f max dL=%.5f limit=%.5f\n", firstDeltaL, maxDeltaL, limit);
        CHECK(maxDeltaL <= limit * 1.02f);
        CHECK(firstDeltaL >= limit * 0.9f);
    }
    // SixDof angular and linear motors
    {
        DriveRig rig;
        setupRig(rig);
        JointDesc jd;
        jd.type = JointType::SixDof;
        jd.bodyA = rig.anchor;
        jd.bodyB = rig.body;
        jd.localFrameA = cyskalyr::RigidTransform{cyskalyr::Vec3{0.0f, 0.0f, 200.0f}, kJointFrameXToY};
        jd.localFrameB = cyskalyr::RigidTransform{cyskalyr::Vec3::zero(), kJointFrameXToY};
        jd.angularAxes[0].motion = AxisMotion::Free;
        jd.angularAxes[0].enableMotor = true;
        jd.angularAxes[0].motorTargetVelocity = 100.0f;
        jd.angularAxes[0].maxMotorForceOrTorque = 2.0e4f;
        jd.linearAxes[2].motion = AxisMotion::Free;
        jd.linearAxes[2].enableMotor = true;
        jd.linearAxes[2].motorTargetVelocity = 10000.0f;
        jd.linearAxes[2].maxMotorForceOrTorque = 300.0f;
        (void)rig.joints.createJoint(jd);
        float maxDeltaL = 0.0f;
        float maxDeltaP = 0.0f;
        cyskalyr::Vec3 prevW = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 prevV = cyskalyr::Vec3::zero();
        for (int f = 0; f < 10; ++f) {
            rig.world.step(kDt);
            const cyskalyr::Vec3 w = rig.world.getBodyAngularVelocity(rig.body);
            const cyskalyr::Vec3 v = rig.world.getBodyLinearVelocity(rig.body);
            maxDeltaL = std::fmax(maxDeltaL, cyskalyr::length(w - prevW) * inertia);
            maxDeltaP = std::fmax(maxDeltaP, cyskalyr::length(v - prevV) * 1.0f);
            prevW = w;
            prevV = v;
        }
        std::printf("  sixdof motors: max dL=%.5f (limit %.5f) max dP=%.5f (limit %.5f) w.y=%.3f v.x=%.3f\n",
                    maxDeltaL, 2.0e4f * kDt, maxDeltaP, 300.0f * kDt, prevW.y, prevV.x);
        CHECK(maxDeltaL <= 2.0e4f * kDt * 1.02f);
        CHECK(maxDeltaL >= 2.0e4f * kDt * 0.9f);
        CHECK(maxDeltaP <= 300.0f * kDt * 1.02f);
        CHECK(maxDeltaP >= 300.0f * kDt * 0.9f);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// 7. Slider at long extension between two dynamic bodies stays on its axis

void testSliderLongExtension() {
    PhysicsWorld world(serialConfig(cyskalyr::Vec3::zero()));
    JointManager joints(world);
    BodyDesc a = dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f}), {0.0, 0.0, 0.0});
    a.angularVelocity = {1.0f, 0.0f, 0.0f};
    a.allowSleep = false;
    const BodyId bodyA = world.createBody(a);
    BodyDesc b = dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{25.0f, 25.0f, 25.0f}), {0.0, 500.0, 0.0});
    b.angularVelocity = {1.0f, 0.0f, 0.0f};
    b.linearVelocity = {0.0f, 0.0f, 500.0f}; // rigid rotation about A's center
    b.allowSleep = false;
    const BodyId bodyB = world.createBody(b);
    JointDesc jd;
    jd.type = JointType::Slider;
    jd.bodyA = bodyA;
    jd.bodyB = bodyB;
    jd.localFrameA = cyskalyr::RigidTransform{cyskalyr::Vec3::zero(), kJointFrameXToY};
    jd.localFrameB = cyskalyr::RigidTransform{cyskalyr::Vec3::zero(), kJointFrameXToY};
    jd.enableLimits = true;
    jd.lowerLimit = 400.0f;
    jd.upperLimit = 550.0f;
    (void)joints.createJoint(jd);

    float maxPerp = 0.0f;
    bool finite = true;
    for (int f = 0; f < 300; ++f) {
        world.step(kDt);
        const auto tfA = world.getBodyTransform(bodyA);
        const cyskalyr::Vec3 d = cyskalyr::Vec3(comOf(world, bodyB) - comOf(world, bodyA));
        const cyskalyr::Vec3 az = cyskalyr::rotate(tfA.rotation, cyskalyr::Vec3::unitZ());
        const cyskalyr::Vec3 ax = cyskalyr::rotate(tfA.rotation, cyskalyr::Vec3::unitX());
        maxPerp = std::fmax(maxPerp, std::fmax(std::fabs(cyskalyr::dot(d, az)), std::fabs(cyskalyr::dot(d, ax))));
        finite = finite && cyskalyr::isFinite(d);
    }
    const cyskalyr::Vec3 d = cyskalyr::Vec3(comOf(world, bodyB) - comOf(world, bodyA));
    std::printf("  slider long extension: max perpendicular error=%.4f extension=%.3f wA.x=%.3f\n", maxPerp,
                cyskalyr::length(d), world.getBodyAngularVelocity(bodyA).x);
    CHECK(finite);
    CHECK(maxPerp < 5.0f);
    CHECK(cyskalyr::length(d) < 560.0f && cyskalyr::length(d) > 390.0f);
}

// ---------------------------------------------------------------------------------------------------------------
// 8. collideConnected and destroyJoint

struct PairCounter final : IContactListener {
    BodyId a;
    BodyId b;
    int count = 0;
    void onEvent(const ContactEvent& e) {
        if ((e.bodyA == a && e.bodyB == b) || (e.bodyA == b && e.bodyB == a)) ++count;
    }
    void onContactAdded(const ContactEvent& e) override { onEvent(e); }
    void onContactPersisted(const ContactEvent& e) override { onEvent(e); }
};

int jointedOverlapContacts(bool collideConnected) {
    PhysicsWorld world(serialConfig(cyskalyr::Vec3::zero()));
    JointManager joints(world);
    const BodyId a = world.createBody(dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f}), {0.0, 0.0, 0.0}));
    const BodyId b = world.createBody(dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f}), {0.0, 80.0, 0.0}));
    PairCounter counter;
    counter.a = a;
    counter.b = b;
    world.setContactListener(&counter);
    JointDesc jd;
    jd.type = JointType::Distance;
    jd.bodyA = a;
    jd.bodyB = b;
    jd.minDistance = 0.0f;
    jd.maxDistance = 80.0f;
    jd.collideConnected = collideConnected;
    const ConstraintId jid = joints.createJoint(jd);
    for (int f = 0; f < 10; ++f) world.step(kDt);
    const int during = counter.count;
    if (!collideConnected) {
        // The exclusion lives as long as the joint: destroying it restores contacts.
        CHECK(world.isCollisionExcluded(a, b));
        CHECK(joints.destroyJoint(jid));
        CHECK(!world.isCollisionExcluded(a, b));
        world.setBodyTransform(b, cyskalyr::WorldRigidTransform{{0.0, 80.0, 0.0}, cyskalyr::Quat::identity()});
        world.setBodyLinearVelocity(b, cyskalyr::Vec3::zero());
        world.setBodyLinearVelocity(a, cyskalyr::Vec3::zero());
        world.step(kDt);
        CHECK(counter.count > during);
    }
    return during;
}

void testCollideConnected() {
    const int excluded = jointedOverlapContacts(false);
    const int included = jointedOverlapContacts(true);
    std::printf("  collideConnected: false -> %d contact events, true -> %d\n", excluded, included);
    CHECK(excluded == 0);
    CHECK(included > 0);
}

void testDestroyJointWakes() {
    PhysicsWorld world(serialConfig());
    JointManager joints(world);
    BodyDesc ceil;
    ceil.motionType = MotionType::Static;
    ceil.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 10.0f});
    ceil.transform.translation = {0.0, 0.0, 500.0};
    const BodyId c = world.createBody(ceil);
    BodyDesc ld = dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{30.0f, 30.0f, 30.0f}), {0.0, 0.0, 400.0});
    ld.linearDamping = 0.5f;
    ld.angularDamping = 0.5f;
    const BodyId lamp = world.createBody(ld);
    JointDesc jd;
    jd.type = JointType::Point;
    jd.bodyA = c;
    jd.bodyB = lamp;
    jd.localFrameA.translation = {0.0f, 0.0f, -50.0f};
    jd.localFrameB.translation = {0.0f, 0.0f, 50.0f};
    const ConstraintId jid = joints.createJoint(jd);
    bool slept = false;
    for (int f = 0; f < 600 && !slept; ++f) {
        world.step(kDt);
        slept = world.isBodySleeping(lamp);
    }
    CHECK(slept);
    const double z0 = world.getBodyTransform(lamp).translation.z;
    CHECK(joints.destroyJoint(jid));
    CHECK(!world.isBodySleeping(lamp));
    for (int f = 0; f < 30; ++f) world.step(kDt);
    const double z1 = world.getBodyTransform(lamp).translation.z;
    std::printf("  destroyJoint wake: z %.3f -> %.3f\n", z0, z1);
    CHECK(z1 < z0 - 50.0);
}

// ---------------------------------------------------------------------------------------------------------------
// 9. Kinematic interactions & sleep

void testJointedToKinematicWakes() {
    PhysicsWorld world(serialConfig());
    JointManager joints(world);
    BodyDesc kd;
    kd.motionType = MotionType::Kinematic;
    kd.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{20.0f, 20.0f, 20.0f});
    kd.transform.translation = {0.0, 0.0, 500.0};
    const BodyId crane = world.createBody(kd);
    BodyDesc ld = dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{30.0f, 30.0f, 30.0f}), {0.0, 0.0, 400.0});
    ld.linearDamping = 0.5f;
    ld.angularDamping = 0.5f;
    const BodyId load = world.createBody(ld);
    JointDesc jd;
    jd.type = JointType::Point;
    jd.bodyA = crane;
    jd.bodyB = load;
    jd.localFrameA.translation = {0.0f, 0.0f, -50.0f};
    jd.localFrameB.translation = {0.0f, 0.0f, 50.0f};
    (void)joints.createJoint(jd);
    bool slept = false;
    for (int f = 0; f < 600 && !slept; ++f) {
        world.step(kDt);
        slept = world.isBodySleeping(load);
    }
    CHECK(slept);
    world.setBodyLinearVelocity(crane, {0.0f, 100.0f, 0.0f});
    for (int f = 0; f < 60; ++f) world.step(kDt);
    const auto pos = world.getBodyTransform(load).translation;
    std::printf("  jointed to kinematic: load y=%.3f sleeping=%d\n", pos.y, world.isBodySleeping(load) ? 1 : 0);
    CHECK(pos.y > 50.0);
    CHECK(!world.isBodySleeping(load));
}

void testSlowPlatform() {
    PhysicsWorld world(serialConfig());
    BodyDesc pd;
    pd.motionType = MotionType::Kinematic;
    pd.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{300.0f, 300.0f, 10.0f});
    pd.transform.translation = {0.0, 0.0, 0.0};
    pd.material.friction = 0.8f;
    const BodyId platform = world.createBody(pd);
    BodyDesc bd = dynamicDesc(std::make_shared<BoxShape>(cyskalyr::Vec3{30.0f, 30.0f, 30.0f}), {0.0, 0.0, 40.0});
    bd.material.friction = 0.8f;
    const BodyId box = world.createBody(bd);
    for (int f = 0; f < 60; ++f) world.step(kDt);
    world.setBodyLinearVelocity(platform, {0.0f, 2.0f, 0.0f});
    for (int f = 0; f < 30; ++f) world.step(kDt);
    const double y0 = world.getBodyTransform(box).translation.y;
    int sleepingFrames = 0;
    int stalledFrames = 0;
    double prevY = y0;
    const int frames = 600;
    for (int f = 0; f < frames; ++f) {
        world.step(kDt);
        if (world.isBodySleeping(box)) ++sleepingFrames;
        const double y = world.getBodyTransform(box).translation.y;
        if (y - prevY < 0.5 * 2.0 * kDt) ++stalledFrames;
        prevY = y;
    }
    const double moved = world.getBodyTransform(box).translation.y - y0;
    std::printf("  slow platform: moved=%.4f (expected %.4f) sleeping frames=%d stalled frames=%d\n", moved,
                2.0 * frames * kDt, sleepingFrames, stalledFrames);
    CHECK(sleepingFrames == 0);
    CHECK(stalledFrames == 0);
    CHECK(std::fabs(moved - 2.0 * frames * kDt) < 1.0);
}

// ---------------------------------------------------------------------------------------------------------------
// 10. Rotating LocalPhysicsGrid: a body at rest in the inertial frame stays at rest in the world.

void testRotatingGrid() {
    LocalGridConfig gc;
    gc.initialAngularVelocity = {0.0f, 0.0f, 0.5f};
    gc.localGravity = cyskalyr::Vec3::zero();
    gc.worldConfig.workerThreads = 1;
    LocalPhysicsGrid station(gc);
    BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(20.0f), {0.0, 500.0, 0.0});
    // At rest in the inertial frame: v_local = -w x r.
    d.linearVelocity = -(cyskalyr::cross(cyskalyr::Vec3{0.0f, 0.0f, 0.5f}, cyskalyr::Vec3{0.0f, 500.0f, 0.0f}));
    d.angularVelocity = {0.0f, 0.0f, -0.5f};
    d.allowSleep = false;
    const BodyId body = station.localWorld().createBody(d);
    const int frames = 120;
    for (int f = 0; f < frames; ++f) station.step(kDt);
    const cyskalyr::WorldRigidTransform local = station.localWorld().getBodyTransform(body);
    const cyskalyr::DVec3 worldPos = station.localToWorld(local).translation;
    const double err = cyskalyr::length(worldPos - cyskalyr::DVec3{0.0, 500.0, 0.0});
    const double localDrift = cyskalyr::length(local.translation - cyskalyr::DVec3{0.0, 500.0, 0.0});
    std::printf("  rotating grid: world error=%.4f cm (local displacement %.3f cm)\n", err, localDrift);
    CHECK(localDrift > 200.0); // it really moved in the rotating frame (about 1 rad of rotation)
    CHECK(err < 10.0);

    // Released from rest in the rotating frame: in the inertial frame it moves in a straight line with the
    // tangential velocity w x r it had when released.
    LocalPhysicsGrid station2(gc);
    BodyDesc d2 = dynamicDesc(std::make_shared<SphereShape>(20.0f), {0.0, 300.0, 0.0});
    d2.allowSleep = false;
    const BodyId body2 = station2.localWorld().createBody(d2);
    const cyskalyr::Vec3 vWorld = station2.localVelocityToWorld(cyskalyr::Vec3{0.0f, 300.0f, 0.0f}, cyskalyr::Vec3::zero());
    for (int f = 0; f < frames; ++f) station2.step(kDt);
    const cyskalyr::DVec3 p2 = station2.localToWorld(station2.localWorld().getBodyTransform(body2)).translation;
    const double t = frames * static_cast<double>(kDt);
    const cyskalyr::DVec3 expected{vWorld.x * t, 300.0 + vWorld.y * t, vWorld.z * t};
    const double err2 = cyskalyr::length(p2 - expected);
    std::printf("  rotating grid release: world error=%.4f cm\n", err2);
    CHECK(err2 < 10.0);
}

} // namespace

// ---------------------------------------------------------------------------------------------------------------
// Solver body: the inverse inertia on six numbers

void testSymmetricInertia() {
    // A solver body is one cache line, its motion another.
    CHECK(sizeof(SolverBody) == 64);
    CHECK(alignof(SolverBody) == 64);
    CHECK(sizeof(SolverBodyMotion) == 64);

    uint32_t state = 0x1234567u;
    auto next = [&state](float lo, float hi) noexcept {
        state = state * 1664525u + 1013904223u;
        return lo + (hi - lo) * (static_cast<float>(state >> 8) / 16777216.0f);
    };
    float worstAsymmetry = 0.0f;
    float worstError = 0.0f;
    bool sameBits = true;
    bool exactlySymmetric = true;
    for (int i = 0; i < 2000; ++i) {
        // The world inverse inertia of a box in a random orientation, as BodyStorage computes it.
        const cyskalyr::Vec3 axis{next(-1.0f, 1.0f), next(-1.0f, 1.0f), next(0.1f, 1.0f)};
        const cyskalyr::Quat q = cyskalyr::Quat::fromAxisAngle(cyskalyr::normalize(axis), next(-3.0f, 3.0f));
        const cyskalyr::Mat3 local = InertiaTensor::box(next(1.0f, 500.0f), {next(5.0f, 80.0f), next(5.0f, 80.0f), next(5.0f, 80.0f)}).inverse();
        const cyskalyr::Mat3 world = InertiaTensor::rotateInvInertia(cyskalyr::Mat3::fromQuat(q), local);
        const float scale = (std::max)({std::fabs(world.c0.x), std::fabs(world.c1.y), std::fabs(world.c2.z)});
        worstAsymmetry = (std::max)({worstAsymmetry, std::fabs(world.c0.y - world.c1.x) / scale,
                                     std::fabs(world.c0.z - world.c2.x) / scale, std::fabs(world.c1.z - world.c2.y) / scale});

        const SymMat3 sym = SymMat3::fromUpper(world);
        const cyskalyr::Mat3 full = sym.toMat3();
        exactlySymmetric = exactlySymmetric && full.c0.y == full.c1.x && full.c0.z == full.c2.x && full.c1.z == full.c2.y;
        exactlySymmetric = exactlySymmetric && full.c0.x == world.c0.x && full.c1.y == world.c1.y && full.c2.z == world.c2.z;
        const cyskalyr::Vec3 v{next(-50.0f, 50.0f), next(-50.0f, 50.0f), next(-50.0f, 50.0f)};
        const cyskalyr::Vec3 a = sym * v;
        const cyskalyr::Vec3 b = full * v;
        sameBits = sameBits && a.x == b.x && a.y == b.y && a.z == b.z;
        const cyskalyr::Vec3 c = world * v;
        worstError = (std::max)(worstError, cyskalyr::length(a - c) / (scale * cyskalyr::length(v)));
    }
    std::printf("  symmetric inertia: asymmetry of R I R^T %.2e, error of the six numbers %.2e (relative)\n",
                static_cast<double>(worstAsymmetry), static_cast<double>(worstError));
    CHECK(exactlySymmetric);
    CHECK(sameBits);           // the six numbers times a vector: the operations of Mat3 times a vector
    CHECK(worstAsymmetry < 1e-5f);
    CHECK(worstError < 1e-5f); // dropping the terms under the diagonal moves a product by rounding only
}

int main() {
    std::printf("[solver body]\n");
    testSymmetricInertia();
    std::printf("[restitution]\n");
    testRestitution();
    testSpeculativeLanding();
    std::printf("[center of mass]\n");
    testCenterOfMass();
    std::printf("[ccd]\n");
    testCcd();
    std::printf("[friction]\n");
    testFrictionInAir();
    std::printf("[warm start]\n");
    testVariableDtWarmStart();
    testWarmTableGrowth();
    std::printf("[joints]\n");
    testMotorLimits();
    testSliderLongExtension();
    testCollideConnected();
    testDestroyJointWakes();
    std::printf("[kinematic & sleep]\n");
    testJointedToKinematicWakes();
    testSlowPlatform();
    std::printf("[local grid]\n");
    testRotatingGrid();

    if (gFailures == 0) {
        std::cout << "[PASS] AuditDynamicsRegression\n";
        return 0;
    }
    return 1;
}
