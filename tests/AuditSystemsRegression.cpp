// Regression tests for the Systems fixes from the 2026-11 code audit.
#include "cyphys/Cyphys.h"

#include <atomic>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <new>
#include <utility>
#include <vector>

namespace {
std::atomic<bool> gTrackAllocs{false};
std::atomic<size_t> gAllocCount{0};
} // namespace

void* operator new(std::size_t size) {
    if (gTrackAllocs.load(std::memory_order_relaxed)) {
        gAllocCount.fetch_add(1, std::memory_order_relaxed);
    }
    if (void* p = std::malloc(size > 0 ? size : 1)) {
        return p;
    }
    throw std::bad_alloc();
}

void* operator new(std::size_t size, std::align_val_t align) {
    if (gTrackAllocs.load(std::memory_order_relaxed)) {
        gAllocCount.fetch_add(1, std::memory_order_relaxed);
    }
    const size_t a = static_cast<size_t>(align);
    const size_t s = size > 0 ? size : a;
#if defined(_MSC_VER)
    if (void* p = _aligned_malloc(s, a)) {
        return p;
    }
#else
    if (void* p = std::aligned_alloc(a, ((s + a - 1) / a) * a)) {
        return p;
    }
#endif
    throw std::bad_alloc();
}

void operator delete(void* ptr) noexcept {
    std::free(ptr);
}

void operator delete(void* ptr, std::size_t) noexcept {
    std::free(ptr);
}

void operator delete(void* ptr, std::align_val_t) noexcept {
#if defined(_MSC_VER)
    _aligned_free(ptr);
#else
    std::free(ptr);
#endif
}

void operator delete(void* ptr, std::size_t, std::align_val_t align) noexcept {
    operator delete(ptr, align);
}

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] AuditSystemsRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

constexpr float kDt = 1.0f / 60.0f;

cyphys::PhysicsWorldConfig singleThreadConfig() {
    cyphys::PhysicsWorldConfig cfg;
    cfg.workerThreads = 1;
    return cfg;
}

void addStaticBox(cyphys::PhysicsWorld& world, const cyphys::WorldPos& pos, const cyphys::Vec3& halfExtents,
                  const cyphys::Quat& rot = cyphys::Quat::identity()) {
    cyphys::BodyDesc d;
    d.motionType = cyphys::MotionType::Static;
    d.shape = std::make_shared<cyphys::BoxShape>(halfExtents);
    d.transform.position = pos;
    d.transform.rotation = rot;
    (void)world.createBody(d);
}

float rotationAngleBetween(const cyphys::Quat& a, const cyphys::Quat& b) {
    cyphys::Quat d = (a.conjugate() * b).normalized();
    const float w = cyphys::math::min(cyphys::math::abs(d.w), 1.0f);
    return 2.0f * cyphys::math::detAcos(w);
}

// ---------------------------------------------------------------------------------------------
// Finding 1: PhysicalAnimation drive target must compensate the bind rotation stored in the anchors.
void testSkeletalDriveAtBindPose() {
    auto cfg = singleThreadConfig();
    cfg.gravity = cyphys::Vec3::zero();
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    const cyphys::Quat qRoot = cyphys::Quat::fromAxisAngle(cyphys::Vec3{0.3f, 0.2f, 1.0f}, 0.7f);
    const cyphys::Quat qChild = (qRoot * cyphys::Quat::fromAxisAngle(cyphys::Vec3{0.0f, 1.0f, 0.4f}, 0.55f)).normalized();
    const cyphys::WorldTransform rootBind{{0.0, 2.0, 0.0}, qRoot};
    const cyphys::WorldTransform childBind{rootBind.transformPoint(cyphys::Vec3{0.0f, 0.5f, 0.0f}), qChild};

    cyphys::SkeletalPhysicsAsset asset;
    asset.bones.resize(2);
    asset.bones[0].name = "Root";
    asset.bones[0].shape = std::make_shared<cyphys::SphereShape>(0.1f);
    asset.bones[0].bindWorldTransform = rootBind;
    asset.bones[1].name = "Child";
    asset.bones[1].parentIndex = 0;
    asset.bones[1].shape = std::make_shared<cyphys::CapsuleShape>(0.06f, 0.15f);
    asset.bones[1].shapeLocalOffset.position = {0.0f, 0.2f, 0.0f};
    asset.bones[1].bindWorldTransform = childBind;
    // CyprismeBridge convention: parentAnchor = child bind pose in parent bone space (incl. rotation R).
    asset.bones[1].parentAnchor = cyphys::Transform{
        rootBind.inverseTransformPointFloat(childBind.position),
        (qRoot.conjugate() * qChild).normalized(),
    };
    asset.bones[1].childAnchor = cyphys::Transform::identity();

    cyphys::SkeletalPhysicsInstance skel(world, joints);
    CHECK(skel.instantiate(asset, cyphys::WorldTransform::identity(), cyphys::SkeletalBodyMode::Kinematic));
    // Root stays animated (kinematic), child is driven by the joint motor toward the animated pose.
    skel.setBranchMode(1, cyphys::SkeletalBodyMode::PhysicalAnimation);
    CHECK(skel.boneMode(0) == cyphys::SkeletalBodyMode::Kinematic);
    std::vector<cyphys::WorldTransform> pose{rootBind, childBind};

    float maxDrift = 0.0f;
    for (int f = 0; f < 180; ++f) {
        skel.syncFromAnimationPose(pose, kDt);
        world.step(kDt);
        const cyphys::Quat rootNow = skel.boneWorldTransform(0).rotation;
        const cyphys::Quat childNow = skel.boneWorldTransform(1).rotation;
        // Relative pose child vs root must stay at the bind relative rotation.
        const cyphys::Quat relNow = rootNow.conjugate() * childNow;
        const cyphys::Quat relBind = qRoot.conjugate() * qChild;
        maxDrift = cyphys::math::max(maxDrift, rotationAngleBetween(relNow, relBind));
    }
    CHECK(skel.isFinite());
    CHECK(maxDrift < 0.03f);
}

// Finding 2: Kinematic bones are velocity-driven and sit exactly on the animated pose after the step.
void testSkeletalKinematicExactTracking() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    cyphys::SkeletalPhysicsAsset asset;
    asset.bones.resize(1);
    asset.bones[0].name = "Hand";
    asset.bones[0].shape = std::make_shared<cyphys::SphereShape>(0.04f);
    asset.bones[0].shapeLocalOffset.position = {0.05f, 0.0f, 0.0f};
    asset.bones[0].bindWorldTransform.position = {0.0, 1.0, 0.0};

    cyphys::SkeletalPhysicsInstance skel(world, joints);
    CHECK(skel.instantiate(asset));

    std::vector<cyphys::WorldTransform> pose(1);
    double maxPosErr = 0.0;
    float maxRotErr = 0.0f;
    bool rayHitEveryFrame = true;
    for (int f = 1; f <= 40; ++f) {
        const double t = static_cast<double>(f) * static_cast<double>(kDt);
        // Fast swing: 25 m/s along X plus a vertical sine, spinning 9 rad/s about a tilted axis.
        pose[0].position = {25.0 * t, 1.0 + 0.3 * static_cast<double>(cyphys::math::detSin(static_cast<float>(t * 6.0))), 0.0};
        pose[0].rotation = cyphys::Quat::fromAxisAngle(cyphys::Vec3{0.2f, 1.0f, 0.3f}, static_cast<float>(9.0 * t));
        skel.syncFromAnimationPose(pose, kDt);
        world.step(kDt);

        const cyphys::WorldTransform bone = skel.boneWorldTransform(0);
        maxPosErr = (std::max)(maxPosErr, (bone.position - pose[0].position).length());
        maxRotErr = cyphys::math::max(maxRotErr, rotationAngleBetween(bone.rotation, pose[0].rotation));

        // The hitbox must be where the animation is *now* (not one frame ahead).
        const cyphys::WorldPos hitboxCenter = pose[0].transformPoint(cyphys::Vec3{0.05f, 0.0f, 0.0f});
        cyphys::QueryFilter qf{};
        cyphys::RaycastHit hit{};
        const bool got = world.queries().raycast(hitboxCenter + cyphys::Vec3d{0.0, 0.0, -1.0}, {0.0f, 0.0f, 1.0f}, 2.0f, qf, hit);
        if (!got || skel.findBoneByBody(hit.bodyId) != 0) rayHitEveryFrame = false;
    }
    CHECK(maxPosErr < 1e-3);
    CHECK(maxRotErr < 5e-3f);
    CHECK(rayHitEveryFrame);
    CHECK(skel.isFinite());
}

// Finding 9 (skeletal): two characters on the same channel collide; adjacent bones are excluded.
void testSkeletalInstancesCollide() {
    auto cfg = singleThreadConfig();
    cfg.gravity = cyphys::Vec3::zero();
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    auto makeAsset = [](double x) {
        cyphys::SkeletalPhysicsAsset a;
        a.bones.resize(2);
        a.bones[0].shape = std::make_shared<cyphys::SphereShape>(0.2f);
        a.bones[0].bindWorldTransform.position = {x, 1.0, 0.0};
        a.bones[1].parentIndex = 0;
        a.bones[1].shape = std::make_shared<cyphys::SphereShape>(0.2f);
        a.bones[1].bindWorldTransform.position = {x, 1.35, 0.0};
        a.bones[1].parentAnchor.position = {0.0f, 0.175f, 0.0f};
        a.bones[1].childAnchor.position = {0.0f, -0.175f, 0.0f};
        a.bones[1].maxDriveTorque = 0.0f;
        return a;
    };

    cyphys::SkeletalPhysicsInstance left(world, joints);
    cyphys::SkeletalPhysicsInstance right(world, joints);
    CHECK(left.instantiate(makeAsset(-1.0), cyphys::WorldTransform::identity(), cyphys::SkeletalBodyMode::Dynamic));
    CHECK(right.instantiate(makeAsset(1.0), cyphys::WorldTransform::identity(), cyphys::SkeletalBodyMode::Dynamic));
    CHECK(world.isCollisionExcluded(left.boneBody(0), left.boneBody(1)));
    CHECK(!world.isCollisionExcluded(left.boneBody(0), right.boneBody(0)));

    for (size_t b = 0; b < 2; ++b) {
        world.setBodyLinearVelocity(left.boneBody(b), {3.0f, 0.0f, 0.0f});
        world.setBodyLinearVelocity(right.boneBody(b), {-3.0f, 0.0f, 0.0f});
    }
    for (int f = 0; f < 90; ++f) world.step(kDt);
    CHECK(left.isFinite() && right.isFinite());
    // Bodies of the two characters bounced off each other instead of passing through.
    CHECK(world.getBodyTransform(left.boneBody(0)).position.x < world.getBodyTransform(right.boneBody(0)).position.x);
    CHECK(world.getBodyTransform(left.boneBody(1)).position.x < world.getBodyTransform(right.boneBody(1)).position.x);

    left.destroy();
    right.destroy();
}

// ---------------------------------------------------------------------------------------------
// Finding 3: cloth resting on a free dynamic box transfers its whole weight (momentum conservation).
void testClothWeightTransfer() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc boxDesc;
    boxDesc.motionType = cyphys::MotionType::Dynamic;
    boxDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{1.5f, 0.25f, 1.5f});
    boxDesc.transform.position = {0.0, 0.0, 0.0};
    boxDesc.massOverride = 4.0f;
    boxDesc.gravityFactor = 0.0f; // only the cloth is pulled by gravity
    boxDesc.linearDamping = 0.0f;
    boxDesc.angularDamping = 0.0f;
    boxDesc.allowSleep = false;
    const cyphys::BodyId box = world.createBody(boxDesc);

    cyphys::XpbdSettings s{};
    s.damping = 0.0f; // no momentum leak into "air drag"
    cyphys::XpbdSoftBody cloth({-1.05, 0.4, -1.05}, s);
    const float particleMass = 0.05f;
    cloth.buildClothGrid(8, 8, 0.3f, particleMass, 0.0001f, 0.01f, false);
    const float clothMass = particleMass * static_cast<float>(cloth.particles().size());

    const int frames = 60;
    for (int f = 0; f < frames; ++f) {
        cloth.step(world, kDt);
        world.step(kDt);
    }
    CHECK(cloth.allFinite());

    // Total momentum must equal the gravity impulse received by the cloth: m_c * g * T.
    const float boxMass = 4.0f;
    const cyphys::Vec3 boxV = world.getBodyLinearVelocity(box);
    float clothMomY = 0.0f;
    for (const auto& p : cloth.particles()) clothMomY += particleMass * p.velocity.y;
    const float totalMomY = boxMass * boxV.y + clothMomY;
    const float expectedMomY = -clothMass * 9.81f * kDt * static_cast<float>(frames);
    CHECK(cyphys::math::abs(totalMomY - expectedMomY) < 0.05f * cyphys::math::abs(expectedMomY));
    // The box was actually dragged down by the cloth weight (about m_c/(m_c+m_b) * g once resting).
    CHECK(boxV.y < -0.5f * (clothMass / (clothMass + boxMass)) * 9.81f * 0.5f);
    // The cloth rests on top of the box (not tunnelled through).
    const double boxTop = world.getBodyTransform(box).position.y + 0.25;
    CHECK(cloth.particleWorldPosition(27).y > boxTop - 0.02);
}

float maxStretch(const cyphys::XpbdSoftBody& sb) {
    float m = 0.0f;
    for (const auto& c : sb.distanceConstraints()) {
        const float d = (sb.particles()[c.j].position - sb.particles()[c.i].position).length();
        m = cyphys::math::max(m, d / c.restLength - 1.0f);
    }
    return m;
}

// Finding 4: a cape hard-pinned to a body behaves like a cape with infinite-mass pins (no extra stretch).
void testHardPinnedCapeStretch() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc barDesc;
    barDesc.motionType = cyphys::MotionType::Kinematic;
    barDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{1.5f, 0.05f, 0.05f});
    barDesc.transform.position = {0.0, 3.0, 0.0};
    const cyphys::BodyId bar = world.createBody(barDesc);

    const uint32_t cols = 10;
    const float spacing = 0.15f;
    // Reference: top row pinned with invMass = 0.
    cyphys::XpbdSoftBody reference({-0.675, 2.9, 0.2});
    reference.buildClothGrid(cols, 12, spacing, 0.1f, 0.0005f, 0.01f, true);
    // Cape: same cloth, top row has mass but is hard-attached to the bar.
    cyphys::XpbdSoftBody cape({-0.675, 2.9, 0.2});
    cape.buildClothGrid(cols, 12, spacing, 0.1f, 0.0005f, 0.01f, false);
    for (uint32_t c = 0; c < cols; ++c) {
        const cyphys::Vec3 anchor{-0.675f + static_cast<float>(c) * spacing, -0.1f, 0.2f};
        cape.attachParticleToBody(c, bar, anchor, 0.0f);
    }

    for (int f = 0; f < 150; ++f) {
        reference.step(world, kDt);
        cape.step(world, kDt);
        world.step(kDt);
    }
    CHECK(reference.allFinite() && cape.allFinite());
    const float refStretch = maxStretch(reference);
    const float capeStretch = maxStretch(cape);
    CHECK(capeStretch < refStretch * 1.1f + 1e-3f);
    // Pinned particles stay exactly on their anchors.
    const auto anchorWorld = world.getBodyTransform(bar).transformPoint(cyphys::Vec3{-0.675f, -0.1f, 0.2f});
    CHECK((cape.particleWorldPosition(0) - anchorWorld).length() < 1e-4);
}

// Optimisation: candidate caching must keep collisions working against bodies far apart.
void testSoftBodyBroadPhaseCandidates() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, -1.0, 0.0}, {20.0f, 1.0f, 20.0f});
    // Many unrelated bodies far away (must not be visited, nor change the result).
    for (int i = 0; i < 50; ++i) {
        addStaticBox(world, {100.0 + 3.0 * i, 5.0, 100.0}, {0.5f, 0.5f, 0.5f});
    }
    cyphys::XpbdSoftBody rope({0.0, 1.0, 0.0});
    rope.buildRope({0.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, 10, 0.05f, 0.0001f, false);
    for (int f = 0; f < 120; ++f) {
        rope.step(world, kDt);
        world.step(kDt);
    }
    CHECK(rope.allFinite());
    // Rope lies on the floor (y ~ particleRadius), not below.
    for (size_t i = 0; i < rope.particles().size(); ++i) {
        const double y = rope.particleWorldPosition(i).y;
        CHECK(y > -0.01 && y < 0.1);
    }
}

// Optimisation: the soft-body step (candidate caching, solve inverse masses) and the surface refit do not
// allocate in steady state.
void testSoftBodyZeroAllocSteadyState() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, -1.0, 0.0}, {20.0f, 1.0f, 20.0f});
    cyphys::BodyDesc ballDesc;
    ballDesc.motionType = cyphys::MotionType::Dynamic;
    ballDesc.shape = std::make_shared<cyphys::SphereShape>(0.3f);
    ballDesc.transform.position = {0.6, 0.3, 0.6};
    (void)world.createBody(ballDesc);

    cyphys::XpbdSoftBody jelly({0.0, 0.0, 0.0});
    jelly.buildTetrahedralBox({0.0f, 1.2f, 0.0f}, {0.8f, 0.8f, 0.8f}, 2, 2, 2, 2.0f, 0.0005f, 0.0001f);
    cyphys::cook::MeshInput surfIn;
    surfIn.vertices.resize(jelly.particles().size());
    for (size_t i = 0; i < jelly.particles().size(); ++i) surfIn.vertices[i] = jelly.particles()[i].position;
    surfIn.indices = jelly.surfaceIndices();
    auto softMesh = cyphys::cook::cookTriangleMesh(surfIn).value;

    for (int f = 0; f < 30; ++f) {
        jelly.step(world, kDt);
        (void)jelly.refitSurfaceMesh(*softMesh);
        world.step(kDt);
    }
    gAllocCount.store(0, std::memory_order_relaxed);
    gTrackAllocs.store(true, std::memory_order_release);
    for (int f = 0; f < 30; ++f) {
        jelly.step(world, kDt);
        (void)jelly.refitSurfaceMesh(*softMesh);
    }
    gTrackAllocs.store(false, std::memory_order_release);
    CHECK(gAllocCount.load() == 0);
    CHECK(jelly.allFinite());
}

// ---------------------------------------------------------------------------------------------
cyphys::CharacterSettings defaultCharacter() {
    cyphys::CharacterSettings cs;
    cs.radius = 0.35f;
    cs.halfHeight = 0.55f;
    cs.stepUpHeight = 0.35f;
    return cs;
}

// Finding 5: climb 0.3 m stairs at walking speed.
void testCharacterClimbsStairs() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, -1.0, 0.0}, {40.0f, 1.0f, 40.0f});
    const int steps = 5;
    const double rise = 0.3;
    const double tread = 0.6;
    for (int i = 0; i < steps; ++i) {
        // Solid steps from the floor up to (i+1)*rise, starting at x = 1 + i*tread.
        const double top = rise * static_cast<double>(i + 1);
        const double x0 = 1.0 + tread * static_cast<double>(i);
        const double len = 20.0 - x0;
        addStaticBox(world, {x0 + 0.5 * len, 0.5 * top, 0.0}, {static_cast<float>(0.5 * len), static_cast<float>(0.5 * top), 2.0f});
    }

    cyphys::CharacterController character(world, {0.0, 0.92, 0.0}, defaultCharacter());
    for (int f = 0; f < 360; ++f) {
        character.update({1.5f, 0.0f, 0.0f}, kDt);
        world.step(kDt);
    }
    const double topY = rise * steps;
    CHECK(character.position().x > 1.0 + tread * (steps - 1) + 0.5);
    CHECK(character.position().y > topY + 0.85);
    CHECK(character.isGrounded());
}

// Finding 6: depenetration when a body ends up inside the capsule.
void testCharacterDepenetration() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, -1.0, 0.0}, {40.0f, 1.0f, 40.0f});

    cyphys::CharacterController character(world, {0.0, 0.92, 0.0}, defaultCharacter());
    for (int f = 0; f < 5; ++f) {
        character.update({0.0f, 0.0f, 0.0f}, kDt);
        world.step(kDt);
    }
    CHECK(character.isGrounded());

    // A wall appears 0.15 m inside the capsule (+X side).
    addStaticBox(world, {0.2 + 1.0, 1.0, 0.0}, {1.0f, 1.0f, 3.0f});
    for (int f = 0; f < 40; ++f) {
        character.update({0.0f, 0.0f, 2.0f}, kDt); // walk along the wall
        world.step(kDt);
    }
    // Pushed out of the wall (capsule surface at or left of x = 0.2) and not stuck.
    CHECK(character.position().x < 0.2 - 0.35 + 0.01);
    CHECK(character.position().z > 1.0);
    CHECK(character.isGrounded());
    CHECK(character.position().y > 0.85 && character.position().y < 1.0);
}

// Finding 7: walking down a 30 degree slope stays grounded.
void testCharacterDescendsSlope() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    const float angle = 0.5235988f; // 30 deg
    // Ramp rising toward +X: top face normal (-sin, cos, 0).
    addStaticBox(world, {0.0, 0.0, 0.0}, {10.0f, 0.5f, 3.0f}, cyphys::Quat::fromAxisAngle(cyphys::Vec3::unitZ(), angle));
    const cyphys::Vec3 n{-cyphys::math::detSin(angle), cyphys::math::detCos(angle), 0.0f};
    const auto surfaceY = [&](double x) {
        // Plane n.p = 0.5 (top face at distance 0.5 from the box centre).
        return (0.5 - static_cast<double>(n.x) * x) / static_cast<double>(n.y);
    };
    const cyphys::CharacterSettings cs = defaultCharacter();
    const double x0 = 4.0;
    // Bottom sphere centre at distance radius from the plane, capsule centre halfHeight above it.
    const cyphys::WorldPos start{
        x0 + static_cast<double>(n.x * (cs.radius + 0.03f)),
        surfaceY(x0) + static_cast<double>(n.y * (cs.radius + 0.03f) + cs.halfHeight),
        0.0,
    };
    cyphys::CharacterController character(world, start, cs);
    int airFrames = 0;
    for (int f = 0; f < 90; ++f) {
        character.update({-3.0f, 0.0f, 0.0f}, kDt);
        world.step(kDt);
        if (f >= 3 && !character.isGrounded()) ++airFrames;
    }
    CHECK(airFrames == 0);
    CHECK(character.position().x < x0 - 3.5);
    // Still hugging the surface.
    const double expectedY = surfaceY(character.position().x + static_cast<double>(-n.x * cs.radius))
        + static_cast<double>(n.y * cs.radius + cs.halfHeight);
    CHECK(std::fabs(character.position().y - expectedY) < 0.1);
}

// ---------------------------------------------------------------------------------------------
struct VehicleRig {
    cyphys::BodyId chassis;
    cyphys::VehicleDesc desc;
};

VehicleRig makeVehicle(cyphys::PhysicsWorld& world, double y = 0.9) {
    VehicleRig rig;
    cyphys::BodyDesc chassisDesc;
    chassisDesc.motionType = cyphys::MotionType::Dynamic;
    chassisDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.9f, 0.35f, 2.0f});
    chassisDesc.transform.position = {0.0, y, 0.0};
    chassisDesc.massOverride = 1200.0f;
    chassisDesc.allowSleep = false;
    rig.chassis = world.createBody(chassisDesc);
    rig.desc.chassisBody = rig.chassis;
    const cyphys::Vec3 attach[4] = {
        {-0.85f, -0.2f, 1.3f}, {0.85f, -0.2f, 1.3f}, {-0.85f, -0.2f, -1.3f}, {0.85f, -0.2f, -1.3f},
    };
    const int pairs[4] = {1, 0, 3, 2};
    for (int i = 0; i < 4; ++i) {
        cyphys::WheelDesc w{};
        w.chassisAttachment = attach[i];
        w.isSteerable = (i < 2);
        w.isDriven = true;
        w.antiRollPairIndex = pairs[i];
        rig.desc.wheels.push_back(w);
    }
    return rig;
}

// Finding 8a: handbrake holds the car on a slope (slope emulated by tilting gravity by 8 degrees).
void testVehicleHandbrakeHoldsOnSlope() {
    auto cfg = singleThreadConfig();
    const float slope = 0.14f;
    cfg.gravity = {0.0f, -9.81f * cyphys::math::detCos(slope), -9.81f * cyphys::math::detSin(slope)};
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, -1.0, 0.0}, {200.0f, 1.0f, 200.0f});
    VehicleRig rig = makeVehicle(world);
    cyphys::VehicleController vehicle(world, rig.desc);
    cyphys::VehicleInput inp{};
    inp.handbrake = true;
    double zAt1s = 0.0;
    for (int f = 0; f < 240; ++f) {
        vehicle.update(inp, kDt);
        world.step(kDt);
        if (f == 59) zAt1s = world.getBodyTransform(rig.chassis).position.z;
    }
    const double zEnd = world.getBodyTransform(rig.chassis).position.z;
    CHECK(std::fabs(zEnd - zAt1s) < 0.03);
    CHECK(cyphys::math::abs(vehicle.forwardSpeed()) < 0.02f);
}

// Finding 8b: braking from speed stops without oscillating around zero; reverse throttle drives backwards.
void testVehicleBrakeAndReverse() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, -1.0, 0.0}, {300.0f, 1.0f, 300.0f});
    VehicleRig rig = makeVehicle(world);
    cyphys::VehicleController vehicle(world, rig.desc);

    cyphys::VehicleInput inp{};
    inp.throttle = 1.0f;
    for (int f = 0; f < 150; ++f) {
        vehicle.update(inp, kDt);
        world.step(kDt);
    }
    CHECK(vehicle.forwardSpeed() > 5.0f);

    inp.throttle = 0.0f;
    inp.brake = 1.0f;
    float prevSpeed = vehicle.forwardSpeed();
    bool monotonic = true;
    double maxZ = -1e30;
    for (int f = 0; f < 240; ++f) {
        vehicle.update(inp, kDt);
        world.step(kDt);
        const float v = vehicle.forwardSpeed();
        if (v > 0.3f && v > prevSpeed + 0.05f) monotonic = false; // constant deceleration while rolling
        prevSpeed = v;
        maxZ = (std::max)(maxZ, world.getBodyTransform(rig.chassis).position.z);
    }
    CHECK(monotonic);
    // Never pushed into reverse by the brake: after stopping, only the suspension pitch rebound moves the
    // chassis centre (a few centimetres), the tire contacts hold.
    CHECK(world.getBodyTransform(rig.chassis).position.z > maxZ - 0.06);
    CHECK(cyphys::math::abs(vehicle.forwardSpeed()) < 0.02f); // stopped and held

    inp.brake = 0.0f;
    inp.throttle = -0.8f;
    for (int f = 0; f < 120; ++f) {
        vehicle.update(inp, kDt);
        world.step(kDt);
    }
    CHECK(vehicle.forwardSpeed() < -2.0f);
    CHECK(world.getBodyTransform(rig.chassis).position.isFinite());
}

// Finding 8c: no damping spike on the first suspension contact frame.
void testVehicleFirstContactNoSpike() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, -1.0, 0.0}, {50.0f, 1.0f, 50.0f});
    VehicleRig rig = makeVehicle(world, 1.6); // dropped from above the suspension reach
    cyphys::VehicleController vehicle(world, rig.desc);
    cyphys::VehicleInput inp{};
    std::vector<bool> wasInContact(rig.desc.wheels.size(), false);
    int firstContacts = 0;
    for (int f = 0; f < 120; ++f) {
        vehicle.update(inp, kDt);
        const auto& states = vehicle.wheelStates();
        for (size_t i = 0; i < states.size(); ++i) {
            if (states[i].inContact && !wasInContact[i]) {
                ++firstContacts;
                const float springOnly = cyphys::math::min(
                    rig.desc.wheels[i].suspensionStiffness * states[i].compression, rig.desc.wheels[i].maxSuspensionForce);
                CHECK(cyphys::math::abs(states[i].suspensionForce - springOnly) <= 1e-3f * springOnly + 1e-3f);
            }
            wasInContact[i] = states[i].inContact;
        }
        world.step(kDt);
    }
    CHECK(firstContacts >= 4);
}

// ---------------------------------------------------------------------------------------------
std::vector<cyphys::RagdollBoneDesc> makeRagdollBones(double x) {
    std::vector<cyphys::RagdollBoneDesc> bones(2);
    bones[0].name = "Pelvis";
    bones[0].shape = std::make_shared<cyphys::SphereShape>(0.2f);
    bones[0].initialTransform.position = {x, 1.0, 0.0};
    bones[0].maxDriveTorque = 0.0f;
    bones[1].name = "Chest";
    bones[1].parentIndex = 0;
    bones[1].shape = std::make_shared<cyphys::SphereShape>(0.2f);
    bones[1].initialTransform.position = {x, 1.35, 0.0};
    bones[1].parentAnchor.position = {0.0f, 0.175f, 0.0f};
    bones[1].childAnchor.position = {0.0f, -0.175f, 0.0f};
    bones[1].maxDriveTorque = 0.0f;
    return bones;
}

// Finding 9: two ragdolls collide; Ragdoll is RAII + movable; FractureCluster rebuild does not leak.
void testRagdollsCollideAndOwnership() {
    auto cfg = singleThreadConfig();
    cfg.gravity = cyphys::Vec3::zero();
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    cyphys::Ragdoll a(world, joints);
    cyphys::Ragdoll b(world, joints);
    CHECK(a.build(makeRagdollBones(-1.0)));
    CHECK(b.build(makeRagdollBones(1.0)));
    CHECK(world.isCollisionExcluded(a.boneBody(0), a.boneBody(1)));
    CHECK(!world.isCollisionExcluded(a.boneBody(0), b.boneBody(0)));
    for (size_t i = 0; i < 2; ++i) {
        world.setBodyLinearVelocity(a.boneBody(i), {3.0f, 0.0f, 0.0f});
        world.setBodyLinearVelocity(b.boneBody(i), {-3.0f, 0.0f, 0.0f});
    }
    for (int f = 0; f < 90; ++f) world.step(kDt);
    CHECK(a.isFinite() && b.isFinite());
    CHECK(a.boneTransform(0).position.x < b.boneTransform(0).position.x);
    CHECK(a.boneTransform(1).position.x < b.boneTransform(1).position.x);

    // Move semantics: ownership transfers, the moved-from ragdoll destroys nothing.
    const cyphys::BodyId aBody = a.boneBody(0);
    const cyphys::ConstraintId aJoint = a.boneJoint(1);
    {
        cyphys::Ragdoll moved(std::move(a));
        CHECK(a.boneCount() == 0);
        CHECK(moved.boneCount() == 2);
        CHECK(world.isBodyValid(aBody));
        cyphys::Ragdoll assigned(world, joints);
        assigned = std::move(moved);
        CHECK(world.isBodyValid(aBody));
        CHECK(joints.isValid(aJoint));
    }
    // Destructor of the final owner released bodies, joint and exclusions.
    CHECK(!world.isBodyValid(aBody));
    CHECK(!joints.isValid(aJoint));
    CHECK(!world.isCollisionExcluded(aBody, b.boneBody(0)));

    // FractureCluster: rebuilding destroys the previous chunks and bonds.
    {
        const size_t jointsBefore = joints.activeJointCount();
        cyphys::FractureCluster wall(world, joints);
        wall.buildBoxGrid({5.0, 0.5, 0.0}, 2, 2, 1, {0.25f, 0.25f, 0.25f}, 1.0f, 1e6f, 1e6f);
        const std::vector<cyphys::BodyId> firstChunks = wall.chunks();
        CHECK(firstChunks.size() == 4);
        wall.buildBoxGrid({5.0, 0.5, 0.0}, 3, 1, 1, {0.25f, 0.25f, 0.25f}, 1.0f, 1e6f, 1e6f);
        for (cyphys::BodyId id : firstChunks) CHECK(!world.isBodyValid(id));
        CHECK(wall.chunks().size() == 3);
        CHECK(joints.activeJointCount() == jointsBefore + wall.bonds().size());
        const std::vector<cyphys::BodyId> secondChunks = wall.chunks();
        wall.destroy();
        for (cyphys::BodyId id : secondChunks) CHECK(!world.isBodyValid(id));
        CHECK(joints.activeJointCount() == jointsBefore);
    }
}

} // namespace

int main() {
    testSkeletalDriveAtBindPose();
    testSkeletalKinematicExactTracking();
    testSkeletalInstancesCollide();
    testClothWeightTransfer();
    testHardPinnedCapeStretch();
    testSoftBodyBroadPhaseCandidates();
    testSoftBodyZeroAllocSteadyState();
    testCharacterClimbsStairs();
    testCharacterDepenetration();
    testCharacterDescendsSlope();
    testVehicleHandbrakeHoldsOnSlope();
    testVehicleBrakeAndReverse();
    testVehicleFirstContactNoSpike();
    testRagdollsCollideAndOwnership();

    if (gFailures == 0) {
        std::cout << "[PASS] AuditSystemsRegression\n";
        return 0;
    }
    return 1;
}
