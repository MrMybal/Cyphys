// Regression tests for the Dynamics fixes from the 2026-11 code audit.
#include "cyphys/Cyphys.h"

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

PhysicsWorldConfig serialConfig(const Vec3& gravity = Vec3{0.0f, -9.81f, 0.0f}) {
    PhysicsWorldConfig cfg;
    cfg.workerThreads = 1;
    cfg.gravity = gravity;
    return cfg;
}

BodyId addFloor(PhysicsWorld& world, float friction = 0.5f, float halfSize = 100.0f) {
    BodyDesc d;
    d.motionType = MotionType::Static;
    d.shape = std::make_shared<BoxShape>(Vec3{halfSize, 1.0f, halfSize});
    d.transform.position = {0.0, -1.0, 0.0};
    d.material.friction = friction;
    return world.createBody(d);
}

BodyDesc dynamicDesc(std::shared_ptr<const Shape> shape, const WorldPos& pos) {
    BodyDesc d;
    d.motionType = MotionType::Dynamic;
    d.shape = std::move(shape);
    d.transform.position = pos;
    d.linearDamping = 0.0f;
    d.angularDamping = 0.0f;
    return d;
}

WorldPos comOf(const PhysicsWorld& world, BodyId id) {
    const auto tf = world.getBodyTransform(id);
    return tf.position + Vec3d(tf.rotation.rotate(world.bodies().localCom[id.index]));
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
    BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.25f), {0.0, 2.25, 0.0});
    d.material.restitution = restitution;
    d.allowSleep = false;
    const BodyId ball = world.createBody(d);

    BounceResult r{};
    float prevVy = 0.0f;
    for (int f = 0; f < 120; ++f) {
        world.step(kDt);
        const float vy = world.getBodyLinearVelocity(ball).y;
        if (prevVy < 0.0f && vy >= prevVy + 0.5f) {
            r.impact = -prevVy;
            r.rebound = vy;
            break;
        }
        prevVy = vy;
    }
    return r;
}

void testRestitution() {
    for (const float e : {0.8f, 0.5f}) {
        const BounceResult r = dropBall(e);
        std::printf("  restitution e=%.2f impact=%.3f rebound=%.3f ratio=%.3f\n", e, r.impact, r.rebound,
                    r.impact > 0.0f ? r.rebound / r.impact : 0.0f);
        CHECK(r.impact > 5.5f);
        CHECK(std::fabs(r.rebound - e * r.impact) < 0.1f * e * r.impact);
    }
    {
        const BounceResult r = dropBall(0.0f);
        std::printf("  restitution e=0 impact=%.3f rebound=%.3f\n", r.impact, r.rebound);
        CHECK(r.rebound < 0.3f);
    }
    // Speculative-only contact: approaching at 0.6 m/s with a 15 mm gap does not touch this step -> no bounce,
    // and the approach velocity is preserved (no "invisible landing" by the relaxation iterations).
    {
        PhysicsWorld world(serialConfig(Vec3::zero()));
        addFloor(world);
        BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.25f), {0.0, 0.265, 0.0});
        d.material.restitution = 0.8f;
        d.material.restitutionThreshold = 0.1f;
        d.linearVelocity = {0.0f, -0.6f, 0.0f};
        d.allowSleep = false;
        const BodyId ball = world.createBody(d);
        world.step(kDt);
        const float vy = world.getBodyLinearVelocity(ball).y;
        const double y = world.getBodyTransform(ball).position.y;
        std::printf("  speculative: vy=%.4f y=%.4f\n", vy, y);
        CHECK(std::fabs(vy + 0.6f) < 0.02f);
        CHECK(std::fabs(y - (0.265 - 0.6 * kDt)) < 1e-3);
        // It then touches and bounces normally.
        float maxVy = -1.0f;
        for (int f = 0; f < 30; ++f) {
            world.step(kDt);
            maxVy = std::fmax(maxVy, world.getBodyLinearVelocity(ball).y);
        }
        CHECK(maxVy > 0.4f && maxVy < 0.55f);
    }
}

// 1b. Speculative landing of a fast drop: the ball must reach the floor, not hover above it.
void testSpeculativeLanding() {
    PhysicsWorld world(serialConfig(Vec3::zero()));
    addFloor(world);
    BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.25f), {0.0, 0.268, 0.0});
    d.linearVelocity = {0.0f, -0.5f, 0.0f};
    d.material.restitution = 0.0f;
    d.allowSleep = false;
    const BodyId ball = world.createBody(d);
    world.step(kDt);
    const float vy1 = world.getBodyLinearVelocity(ball).y;
    std::printf("  speculative landing: vy after 1 step=%.4f\n", vy1);
    CHECK(std::fabs(vy1 + 0.5f) < 0.02f);
    for (int f = 0; f < 10; ++f) world.step(kDt);
    const double y = world.getBodyTransform(ball).position.y;
    CHECK(y < 0.2515 && y > 0.24);
}

// ---------------------------------------------------------------------------------------------------------------
// 2. Center of mass

void freeFlight(std::shared_ptr<const Shape> shape, const char* label) {
    PhysicsWorld world(serialConfig());
    BodyDesc d = dynamicDesc(std::move(shape), {0.0, 10.0, 0.0});
    d.linearVelocity = {1.0f, 5.0f, 0.0f};
    d.angularVelocity = {0.0f, 0.0f, 3.0f};
    d.allowSleep = false;
    const BodyId body = world.createBody(d);
    const Vec3 com = world.bodies().localCom[body.index];
    std::printf("  %s: localCom=(%.3f, %.3f, %.3f)\n", label, com.x, com.y, com.z);
    CHECK(com.length() > 0.5f);

    const WorldPos c0 = comOf(world, body);
    const int frames = 60;
    for (int f = 0; f < frames; ++f) world.step(kDt);
    const double t = frames * static_cast<double>(kDt);
    // Symplectic Euler over n substeps: y = y0 + v0 t - g h^2 n (n + 1) / 2.
    const double n = frames * 4.0;
    const double h = static_cast<double>(kDt) / 4.0;
    const WorldPos expected{c0.x + 1.0 * t, c0.y + 5.0 * t - 9.81 * h * h * n * (n + 1.0) * 0.5, c0.z};
    const WorldPos c1 = comOf(world, body);
    const Vec3 w = world.getBodyAngularVelocity(body);
    std::printf("  %s: COM error=%.5f m, w=(%.4f, %.4f, %.4f)\n", label, (c1 - expected).length(), w.x, w.y, w.z);
    CHECK((c1 - expected).length() < 2e-3);
    CHECK(std::fabs(w.z - 3.0f) < 1e-3f && std::fabs(w.x) < 1e-3f && std::fabs(w.y) < 1e-3f);
}

std::shared_ptr<const Shape> offsetCube(const Vec3& offset, float half) {
    std::vector<Vec3> pts;
    for (int i = 0; i < 8; ++i) {
        pts.push_back(offset + Vec3{(i & 1) ? half : -half, (i & 2) ? half : -half, (i & 4) ? half : -half});
    }
    auto hull = cook::cookConvexHull(pts);
    return hull.value;
}

// A thin base plate carrying a block raised on top of it (overhanging by upperOffsetX). With the block
// overhanging the support edge the COM lies outside the footprint and the body must topple about that edge
// (until the block hits the floor at ~52 degrees); with a small offset it must stay upright.
bool toppleTest(float upperOffsetX) {
    PhysicsWorld world(serialConfig());
    addFloor(world, 0.8f);
    std::vector<SubShape> children;
    children.push_back(SubShape{std::make_shared<BoxShape>(Vec3{0.5f, 0.05f, 0.5f}), Transform{Vec3::zero(), Quat::identity()}, 0});
    children.push_back(SubShape{std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f}),
                                Transform{Vec3{upperOffsetX, 1.6f, 0.0f}, Quat::identity()}, 1});
    auto compound = std::make_shared<CompoundShape>(std::move(children));
    BodyDesc d = dynamicDesc(compound, {0.0, 0.05, 0.0});
    const BodyId body = world.createBody(d);
    for (int f = 0; f < 120; ++f) world.step(kDt);
    const Vec3 up = world.getBodyTransform(body).rotation.rotate(Vec3::unitY());
    std::printf("  topple offset=%.2f: com.x=%.3f up=(%.3f, %.3f, %.3f)\n", upperOffsetX,
                world.bodies().localCom[body.index].x, up.x, up.y, up.z);
    return up.y < 0.7f && up.x > 0.5f;
}

void testCenterOfMass() {
    {
        std::vector<SubShape> children;
        children.push_back(SubShape{std::make_shared<SphereShape>(0.5f), Transform{Vec3{1.0f, 0.0f, 0.0f}, Quat::identity()}, 0});
        freeFlight(std::make_shared<CompoundShape>(std::move(children)), "compound");
    }
    auto hull = offsetCube(Vec3{2.0f, 0.0f, 0.0f}, 0.4f);
    CHECK(hull != nullptr);
    if (hull) {
        freeFlight(hull, "hull");
    }
    CHECK(toppleTest(0.9f));   // COM beyond the support edge: must topple about it
    CHECK(!toppleTest(0.2f));  // COM inside the footprint: must stay upright
}

// ---------------------------------------------------------------------------------------------------------------
// 3. CCD

void testCcd() {
    {
        PhysicsWorld world(serialConfig());
        addFloor(world, 0.6f, 400.0f);
        BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.25f), {-300.0, 0.25, 0.0});
        d.enableCcd = true;
        d.linearVelocity = {30.0f, 0.0f, 0.0f};
        d.angularVelocity = {0.0f, 0.0f, -120.0f}; // rolling without slipping
        d.allowSleep = false;
        const BodyId ball = world.createBody(d);
        float minSpeed = 1e9f;
        for (int f = 0; f < 60; ++f) {
            world.step(kDt);
            minSpeed = std::fmin(minSpeed, world.getBodyLinearVelocity(ball).x);
        }
        const auto pos = world.getBodyTransform(ball).position;
        std::printf("  ccd rolling: min vx=%.3f x=%.2f y=%.3f\n", minSpeed, pos.x, pos.y);
        CHECK(minSpeed > 28.0f);
        CHECK(pos.x > -300.0 + 28.0);
        CHECK(std::fabs(pos.y - 0.25) < 0.05);
    }
    {
        PhysicsWorld world(serialConfig(Vec3::zero()));
        BodyDesc wall;
        wall.motionType = MotionType::Static;
        wall.shape = std::make_shared<BoxShape>(Vec3{0.01f, 2.0f, 2.0f}); // 2 cm thick
        wall.transform.position = {5.0, 0.0, 0.0};
        (void)world.createBody(wall);
        BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.005f), {0.0, 0.0, 0.0}); // 1 cm bullet
        d.enableCcd = true;
        d.linearVelocity = {600.0f, 0.0f, 0.0f};
        const BodyId bullet = world.createBody(d);
        bool passed = false;
        for (int f = 0; f < 20; ++f) {
            world.step(kDt);
            if (world.getBodyTransform(bullet).position.x > 4.99) passed = true;
        }
        std::printf("  ccd bullet: x=%.4f vx=%.2f\n", world.getBodyTransform(bullet).position.x,
                    world.getBodyLinearVelocity(bullet).x);
        CHECK(!passed);
    }
    {
        // A trigger volume and an excluded body in front of the wall must not hide the wall from the CCD cast.
        PhysicsWorld world(serialConfig(Vec3::zero()));
        BodyDesc wall;
        wall.motionType = MotionType::Static;
        wall.shape = std::make_shared<BoxShape>(Vec3{0.01f, 2.0f, 2.0f});
        wall.transform.position = {5.0, 0.0, 0.0};
        (void)world.createBody(wall);
        BodyDesc trigger;
        trigger.motionType = MotionType::Static;
        trigger.isTrigger = true;
        trigger.shape = std::make_shared<BoxShape>(Vec3{0.5f, 2.0f, 2.0f});
        trigger.transform.position = {2.0, 0.0, 0.0};
        (void)world.createBody(trigger);
        BodyDesc ghost;
        ghost.motionType = MotionType::Static;
        ghost.shape = std::make_shared<BoxShape>(Vec3{0.2f, 2.0f, 2.0f});
        ghost.transform.position = {3.5, 0.0, 0.0};
        const BodyId ghostId = world.createBody(ghost);
        BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.005f), {0.0, 0.0, 0.0});
        d.enableCcd = true;
        d.linearVelocity = {600.0f, 0.0f, 0.0f};
        const BodyId bullet = world.createBody(d);
        world.addCollisionExclusion(bullet, ghostId);
        bool passed = false;
        bool stoppedEarly = false;
        for (int f = 0; f < 20; ++f) {
            world.step(kDt);
            const double x = world.getBodyTransform(bullet).position.x;
            if (x > 4.99) passed = true;
            if (f == 19 && x < 4.5) stoppedEarly = true;
        }
        std::printf("  ccd bullet behind trigger/excluded: x=%.4f\n", world.getBodyTransform(bullet).position.x);
        CHECK(!passed);
        CHECK(!stoppedEarly); // flew through the trigger and the excluded body, stopped by the wall
    }
}

// ---------------------------------------------------------------------------------------------------------------
// 4. Friction must vanish once the normal impulse is gone (no friction in the air)

void testFrictionInAir() {
    PhysicsWorld world(serialConfig());
    addFloor(world, 1.0f);
    BodyDesc d = dynamicDesc(std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f}), {0.0, 0.5, 0.0});
    d.material.friction = 1.0f;
    d.allowSleep = false;
    const BodyId box = world.createBody(d);
    for (int f = 0; f < 30; ++f) world.step(kDt);
    world.setBodyLinearVelocity(box, {3.0f, 0.0f, 0.0f});
    for (int f = 0; f < 3; ++f) world.step(kDt); // sliding: friction accumulates tangent impulse
    const float vx0 = world.getBodyLinearVelocity(box).x;
    world.setBodyLinearVelocity(box, {vx0, 2.0f, 0.0f}); // jump
    world.setBodyAngularVelocity(box, Vec3::zero());
    world.step(kDt);
    world.step(kDt);
    const float vx1 = world.getBodyLinearVelocity(box).x;
    std::printf("  friction in air: vx before=%.4f after=%.4f\n", vx0, vx1);
    CHECK(std::fabs(vx1 - vx0) < 1e-3f);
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
        BodyDesc d = dynamicDesc(std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f}), {0.0, 0.5 + k * 1.0, 0.0});
        d.allowSleep = false;
        box = world.createBody(d);
    }
    for (int f = 0; f < 240; ++f) world.step(kDt);
    const double y0 = world.getBodyTransform(box).position.y;
    float maxVy = 0.0f;
    double maxDy = 0.0;
    const float dts[] = {1.0f / 30.0f, 1.0f / 240.0f, 1.0f / 60.0f, 1.0f / 144.0f};
    for (int f = 0; f < 200; ++f) {
        world.step(dts[f % 4]);
        maxVy = std::fmax(maxVy, std::fabs(world.getBodyLinearVelocity(box).y));
        maxDy = std::fmax(maxDy, std::fabs(world.getBodyTransform(box).position.y - y0));
    }
    std::printf("  variable dt: max|vy|=%.5f max|dy|=%.5f\n", maxVy, maxDy);
    CHECK(maxVy < 0.02f);
    CHECK(maxDy < 0.005);
}

// 5b. Warm-start table: grows instead of dropping impulses, evicts stale entries.
void testWarmTableGrowth() {
    BodyStorage storage(12000);
    BodyDesc floor;
    floor.motionType = MotionType::Static;
    floor.shape = std::make_shared<BoxShape>(Vec3{1.0f, 1.0f, 1.0f});
    const BodyId floorId = storage.allocate(floor);
    auto sphere = std::make_shared<SphereShape>(0.5f);
    constexpr uint32_t kBodies = 10000; // 10000 points > 16384 / 2: the initial table must grow
    std::vector<ContactManifold> manifolds;
    manifolds.reserve(kBodies);
    for (uint32_t i = 0; i < kBodies; ++i) {
        BodyDesc d = dynamicDesc(sphere, {static_cast<double>(i) * 2.0, 0.5, 0.0});
        const BodyId id = storage.allocate(d);
        ContactManifold m;
        m.bodyA = floorId;
        m.bodyB = id;
        m.indexA = floorId.index;
        m.indexB = id.index;
        m.normal = Vec3::unitY();
        ContactPoint cp;
        cp.localPointA = Vec3{static_cast<float>(i) * 2.0f, 0.0f, 0.0f};
        cp.localPointB = Vec3{0.0f, -0.5f, 0.0f};
        cp.separation = -0.001f;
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
        solver.solveIslands(storage, manifolds, islands, count, Vec3{0.0f, -9.81f, 0.0f}, kDt, stepIndex, settings, js);
    }
    std::printf("  warm table: entries=%zu capacity %zu -> %zu\n", solver.warmStartEntryCount(), initialCapacity,
                solver.warmStartCapacity());
    CHECK(solver.warmStartEntryCount() == kBodies);
    CHECK(solver.warmStartCapacity() >= 2 * kBodies);
    // Warm-started impulses are found again (resting sphere: impulse ~ m g h per substep).
    const float expected = (1.0f / storage.invMass[manifolds[0].indexB]) * 9.81f * kDt / 4.0f;
    CHECK(std::fabs(manifolds[0].points[0].normalImpulse - expected) < 0.25f * expected);

    // Only 10 contacts remain: at the next eviction step (multiple of 32) the 9990 stale entries are reclaimed.
    manifolds.resize(10);
    const size_t count = builder.build(storage, manifolds, noPairs, islands);
    solver.solveIslands(storage, manifolds, islands, count, Vec3{0.0f, -9.81f, 0.0f}, kDt, 64, settings, js);
    std::printf("  warm table after eviction: entries=%zu\n", solver.warmStartEntryCount());
    CHECK(solver.warmStartEntryCount() == 10);
}

// ---------------------------------------------------------------------------------------------------------------
// 6. Motor / drive torque limits (delivered impulse per step <= limit * dt)

struct DriveRig {
    PhysicsWorld world{serialConfig(Vec3::zero())};
    JointManager joints{world};
    BodyId anchor;
    BodyId body;
};

void setupRig(DriveRig& rig) {
    BodyDesc a;
    a.motionType = MotionType::Static;
    a.shape = std::make_shared<BoxShape>(Vec3{0.1f, 0.1f, 0.1f});
    a.transform.position = {0.0, 0.0, 0.0};
    rig.anchor = rig.world.createBody(a);
    BodyDesc b = dynamicDesc(std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f}), {0.0, 2.0, 0.0});
    b.massOverride = 1.0f; // I = 1/6 about every axis
    b.allowSleep = false;
    rig.body = rig.world.createBody(b);
}

void testMotorLimits() {
    const float inertia = 1.0f / 6.0f;
    // ConeTwist angular drive
    {
        DriveRig rig;
        setupRig(rig);
        JointDesc jd;
        jd.type = JointType::ConeTwist;
        jd.bodyA = rig.anchor;
        jd.bodyB = rig.body;
        jd.localFrameA.position = {0.0f, 2.0f, 0.0f};
        jd.localFrameB.position = {0.0f, 0.0f, 0.0f}; // anchor at B's COM: the point constraint applies no torque
        jd.twistLowerLimit = -3.0f;
        jd.twistUpperLimit = 3.0f;
        jd.swingLimitY = 1.5f;
        jd.swingLimitZ = 1.5f;
        jd.enableAngularDrive = true;
        jd.targetRelativeRotation = Quat::fromAxisAngle(Vec3::unitX(), 1.0f);
        jd.driveStiffness = 1.0e5f;
        jd.driveDamping = 0.0f;
        jd.maxDriveTorque = 2.0f;
        (void)rig.joints.createJoint(jd);
        float maxDeltaL = 0.0f;
        float firstDeltaL = 0.0f;
        Vec3 prevW = Vec3::zero();
        for (int f = 0; f < 10; ++f) {
            rig.world.step(kDt);
            const Vec3 w = rig.world.getBodyAngularVelocity(rig.body);
            const float dL = (w - prevW).length() * inertia;
            if (f == 0) firstDeltaL = dL;
            maxDeltaL = std::fmax(maxDeltaL, dL);
            prevW = w;
        }
        const float limit = 2.0f * kDt;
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
        jd.localFrameA.position = {0.0f, 2.0f, 0.0f};
        jd.localFrameB.position = {0.0f, 0.0f, 0.0f};
        jd.angularAxes[0].motion = AxisMotion::Free;
        jd.angularAxes[0].enableMotor = true;
        jd.angularAxes[0].motorTargetVelocity = 100.0f;
        jd.angularAxes[0].maxMotorForceOrTorque = 2.0f;
        jd.linearAxes[2].motion = AxisMotion::Free;
        jd.linearAxes[2].enableMotor = true;
        jd.linearAxes[2].motorTargetVelocity = 100.0f;
        jd.linearAxes[2].maxMotorForceOrTorque = 3.0f;
        (void)rig.joints.createJoint(jd);
        float maxDeltaL = 0.0f;
        float maxDeltaP = 0.0f;
        Vec3 prevW = Vec3::zero();
        Vec3 prevV = Vec3::zero();
        for (int f = 0; f < 10; ++f) {
            rig.world.step(kDt);
            const Vec3 w = rig.world.getBodyAngularVelocity(rig.body);
            const Vec3 v = rig.world.getBodyLinearVelocity(rig.body);
            maxDeltaL = std::fmax(maxDeltaL, (w - prevW).length() * inertia);
            maxDeltaP = std::fmax(maxDeltaP, (v - prevV).length() * 1.0f);
            prevW = w;
            prevV = v;
        }
        std::printf("  sixdof motors: max dL=%.5f (limit %.5f) max dP=%.5f (limit %.5f) w.x=%.3f v.z=%.3f\n",
                    maxDeltaL, 2.0f * kDt, maxDeltaP, 3.0f * kDt, prevW.x, prevV.z);
        CHECK(maxDeltaL <= 2.0f * kDt * 1.02f);
        CHECK(maxDeltaL >= 2.0f * kDt * 0.9f);
        CHECK(maxDeltaP <= 3.0f * kDt * 1.02f);
        CHECK(maxDeltaP >= 3.0f * kDt * 0.9f);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// 7. Slider at long extension between two dynamic bodies stays on its axis

void testSliderLongExtension() {
    PhysicsWorld world(serialConfig(Vec3::zero()));
    JointManager joints(world);
    BodyDesc a = dynamicDesc(std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f}), {0.0, 0.0, 0.0});
    a.angularVelocity = {0.0f, 0.0f, 1.0f};
    a.allowSleep = false;
    const BodyId bodyA = world.createBody(a);
    BodyDesc b = dynamicDesc(std::make_shared<BoxShape>(Vec3{0.25f, 0.25f, 0.25f}), {5.0, 0.0, 0.0});
    b.angularVelocity = {0.0f, 0.0f, 1.0f};
    b.linearVelocity = {0.0f, 5.0f, 0.0f}; // rigid rotation about A's center
    b.allowSleep = false;
    const BodyId bodyB = world.createBody(b);
    JointDesc jd;
    jd.type = JointType::Slider;
    jd.bodyA = bodyA;
    jd.bodyB = bodyB;
    jd.localFrameA.position = {0.0f, 0.0f, 0.0f};
    jd.localFrameB.position = {0.0f, 0.0f, 0.0f};
    jd.enableLimits = true;
    jd.lowerLimit = 4.0f;
    jd.upperLimit = 5.5f;
    (void)joints.createJoint(jd);

    float maxPerp = 0.0f;
    bool finite = true;
    for (int f = 0; f < 300; ++f) {
        world.step(kDt);
        const auto tfA = world.getBodyTransform(bodyA);
        const Vec3 d = (comOf(world, bodyB) - comOf(world, bodyA)).toFloat();
        const Vec3 ay = tfA.rotation.rotate(Vec3::unitY());
        const Vec3 az = tfA.rotation.rotate(Vec3::unitZ());
        maxPerp = std::fmax(maxPerp, std::fmax(std::fabs(d.dot(ay)), std::fabs(d.dot(az))));
        finite = finite && d.isFinite();
    }
    const Vec3 d = (comOf(world, bodyB) - comOf(world, bodyA)).toFloat();
    std::printf("  slider long extension: max perpendicular error=%.4f extension=%.3f wA.z=%.3f\n", maxPerp,
                d.length(), world.getBodyAngularVelocity(bodyA).z);
    CHECK(finite);
    CHECK(maxPerp < 0.05f);
    CHECK(d.length() < 5.6f && d.length() > 3.9f);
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
    PhysicsWorld world(serialConfig(Vec3::zero()));
    JointManager joints(world);
    const BodyId a = world.createBody(dynamicDesc(std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f}), {0.0, 0.0, 0.0}));
    const BodyId b = world.createBody(dynamicDesc(std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f}), {0.8, 0.0, 0.0}));
    PairCounter counter;
    counter.a = a;
    counter.b = b;
    world.setContactListener(&counter);
    JointDesc jd;
    jd.type = JointType::Distance;
    jd.bodyA = a;
    jd.bodyB = b;
    jd.minDistance = 0.0f;
    jd.maxDistance = 0.8f;
    jd.collideConnected = collideConnected;
    const ConstraintId jid = joints.createJoint(jd);
    for (int f = 0; f < 10; ++f) world.step(kDt);
    const int during = counter.count;
    if (!collideConnected) {
        // The exclusion lives as long as the joint: destroying it restores contacts.
        CHECK(world.isCollisionExcluded(a, b));
        CHECK(joints.destroyJoint(jid));
        CHECK(!world.isCollisionExcluded(a, b));
        world.setBodyTransform(b, WorldTransform{{0.8, 0.0, 0.0}, Quat::identity()});
        world.setBodyLinearVelocity(b, Vec3::zero());
        world.setBodyLinearVelocity(a, Vec3::zero());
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
    ceil.shape = std::make_shared<BoxShape>(Vec3{0.5f, 0.1f, 0.5f});
    ceil.transform.position = {0.0, 5.0, 0.0};
    const BodyId c = world.createBody(ceil);
    BodyDesc ld = dynamicDesc(std::make_shared<BoxShape>(Vec3{0.3f, 0.3f, 0.3f}), {0.0, 4.0, 0.0});
    ld.linearDamping = 0.5f;
    ld.angularDamping = 0.5f;
    const BodyId lamp = world.createBody(ld);
    JointDesc jd;
    jd.type = JointType::Point;
    jd.bodyA = c;
    jd.bodyB = lamp;
    jd.localFrameA.position = {0.0f, -0.5f, 0.0f};
    jd.localFrameB.position = {0.0f, 0.5f, 0.0f};
    const ConstraintId jid = joints.createJoint(jd);
    bool slept = false;
    for (int f = 0; f < 600 && !slept; ++f) {
        world.step(kDt);
        slept = world.isBodySleeping(lamp);
    }
    CHECK(slept);
    const double y0 = world.getBodyTransform(lamp).position.y;
    CHECK(joints.destroyJoint(jid));
    CHECK(!world.isBodySleeping(lamp));
    for (int f = 0; f < 30; ++f) world.step(kDt);
    const double y1 = world.getBodyTransform(lamp).position.y;
    std::printf("  destroyJoint wake: y %.3f -> %.3f\n", y0, y1);
    CHECK(y1 < y0 - 0.5);
}

// ---------------------------------------------------------------------------------------------------------------
// 9. Kinematic interactions & sleep

void testJointedToKinematicWakes() {
    PhysicsWorld world(serialConfig());
    JointManager joints(world);
    BodyDesc kd;
    kd.motionType = MotionType::Kinematic;
    kd.shape = std::make_shared<BoxShape>(Vec3{0.2f, 0.2f, 0.2f});
    kd.transform.position = {0.0, 5.0, 0.0};
    const BodyId crane = world.createBody(kd);
    BodyDesc ld = dynamicDesc(std::make_shared<BoxShape>(Vec3{0.3f, 0.3f, 0.3f}), {0.0, 4.0, 0.0});
    ld.linearDamping = 0.5f;
    ld.angularDamping = 0.5f;
    const BodyId load = world.createBody(ld);
    JointDesc jd;
    jd.type = JointType::Point;
    jd.bodyA = crane;
    jd.bodyB = load;
    jd.localFrameA.position = {0.0f, -0.5f, 0.0f};
    jd.localFrameB.position = {0.0f, 0.5f, 0.0f};
    (void)joints.createJoint(jd);
    bool slept = false;
    for (int f = 0; f < 600 && !slept; ++f) {
        world.step(kDt);
        slept = world.isBodySleeping(load);
    }
    CHECK(slept);
    world.setBodyLinearVelocity(crane, {1.0f, 0.0f, 0.0f});
    for (int f = 0; f < 60; ++f) world.step(kDt);
    const auto pos = world.getBodyTransform(load).position;
    std::printf("  jointed to kinematic: load x=%.3f sleeping=%d\n", pos.x, world.isBodySleeping(load) ? 1 : 0);
    CHECK(pos.x > 0.5);
    CHECK(!world.isBodySleeping(load));
}

void testSlowPlatform() {
    PhysicsWorld world(serialConfig());
    BodyDesc pd;
    pd.motionType = MotionType::Kinematic;
    pd.shape = std::make_shared<BoxShape>(Vec3{3.0f, 0.1f, 3.0f});
    pd.transform.position = {0.0, 0.0, 0.0};
    pd.material.friction = 0.8f;
    const BodyId platform = world.createBody(pd);
    BodyDesc bd = dynamicDesc(std::make_shared<BoxShape>(Vec3{0.3f, 0.3f, 0.3f}), {0.0, 0.4, 0.0});
    bd.material.friction = 0.8f;
    const BodyId box = world.createBody(bd);
    for (int f = 0; f < 60; ++f) world.step(kDt);
    world.setBodyLinearVelocity(platform, {0.02f, 0.0f, 0.0f});
    for (int f = 0; f < 30; ++f) world.step(kDt);
    const double x0 = world.getBodyTransform(box).position.x;
    int sleepingFrames = 0;
    int stalledFrames = 0;
    double prevX = x0;
    const int frames = 600;
    for (int f = 0; f < frames; ++f) {
        world.step(kDt);
        if (world.isBodySleeping(box)) ++sleepingFrames;
        const double x = world.getBodyTransform(box).position.x;
        if (x - prevX < 0.5 * 0.02 * kDt) ++stalledFrames;
        prevX = x;
    }
    const double moved = world.getBodyTransform(box).position.x - x0;
    std::printf("  slow platform: moved=%.4f (expected %.4f) sleeping frames=%d stalled frames=%d\n", moved,
                0.02 * frames * kDt, sleepingFrames, stalledFrames);
    CHECK(sleepingFrames == 0);
    CHECK(stalledFrames == 0);
    CHECK(std::fabs(moved - 0.02 * frames * kDt) < 0.01);
}

// ---------------------------------------------------------------------------------------------------------------
// 10. Rotating LocalPhysicsGrid: a body at rest in the inertial frame stays at rest in the world.

void testRotatingGrid() {
    LocalGridConfig gc;
    gc.initialAngularVelocity = {0.0f, 0.5f, 0.0f};
    gc.localGravity = Vec3::zero();
    gc.worldConfig.workerThreads = 1;
    LocalPhysicsGrid station(gc);
    BodyDesc d = dynamicDesc(std::make_shared<SphereShape>(0.2f), {5.0, 0.0, 0.0});
    // At rest in the inertial frame: v_local = -w x r.
    d.linearVelocity = -(Vec3{0.0f, 0.5f, 0.0f}.cross(Vec3{5.0f, 0.0f, 0.0f}));
    d.angularVelocity = {0.0f, -0.5f, 0.0f};
    d.allowSleep = false;
    const BodyId body = station.localWorld().createBody(d);
    const int frames = 120;
    for (int f = 0; f < frames; ++f) station.step(kDt);
    const WorldTransform local = station.localWorld().getBodyTransform(body);
    const WorldPos worldPos = station.localToWorld(local).position;
    const double err = (worldPos - WorldPos{5.0, 0.0, 0.0}).length();
    const double localDrift = (local.position - WorldPos{5.0, 0.0, 0.0}).length();
    std::printf("  rotating grid: world error=%.4f m (local displacement %.3f m)\n", err, localDrift);
    CHECK(localDrift > 2.0); // it really moved in the rotating frame (about 1 rad of rotation)
    CHECK(err < 0.1);

    // Released from rest in the rotating frame: in the inertial frame it moves in a straight line with the
    // tangential velocity w x r it had when released.
    LocalPhysicsGrid station2(gc);
    BodyDesc d2 = dynamicDesc(std::make_shared<SphereShape>(0.2f), {3.0, 0.0, 0.0});
    d2.allowSleep = false;
    const BodyId body2 = station2.localWorld().createBody(d2);
    const Vec3 vWorld = station2.localVelocityToWorld(Vec3{3.0f, 0.0f, 0.0f}, Vec3::zero());
    for (int f = 0; f < frames; ++f) station2.step(kDt);
    const WorldPos p2 = station2.localToWorld(station2.localWorld().getBodyTransform(body2)).position;
    const double t = frames * static_cast<double>(kDt);
    const WorldPos expected{3.0 + vWorld.x * t, vWorld.y * t, vWorld.z * t};
    const double err2 = (p2 - expected).length();
    std::printf("  rotating grid release: world error=%.4f m\n", err2);
    CHECK(err2 < 0.1);
}

} // namespace

int main() {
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
