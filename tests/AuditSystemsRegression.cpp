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

// Joint frame rotation taking local X -> +Y, Y -> +Z, Z -> +X: the twist axis (frame X) lies along the
// bone's +Y, the swing axes along its +Z and +X.
constexpr cyskalyr::Quat kTwistAlongY{0.5f, 0.5f, 0.5f, 0.5f};

cyphys::PhysicsWorldConfig singleThreadConfig() {
    cyphys::PhysicsWorldConfig cfg;
    cfg.workerThreads = 1;
    return cfg;
}

void addStaticBox(cyphys::PhysicsWorld& world, const cyskalyr::DVec3& pos, const cyskalyr::Vec3& halfExtents,
                  const cyskalyr::Quat& rot = cyskalyr::Quat::identity()) {
    cyphys::BodyDesc d;
    d.motionType = cyphys::MotionType::Static;
    d.shape = std::make_shared<cyphys::BoxShape>(halfExtents);
    d.transform.translation = pos;
    d.transform.rotation = rot;
    (void)world.createBody(d);
}

float rotationAngleBetween(const cyskalyr::Quat& a, const cyskalyr::Quat& b) {
    cyskalyr::Quat d = cyskalyr::normalizeOr(cyskalyr::conjugate(a) * b, cyskalyr::Quat::identity(), 1e-6f);
    const float w = (cyskalyr::min)(cyskalyr::abs(d.w), 1.0f);
    return 2.0f * cyskalyr::acos(w);
}

// ---------------------------------------------------------------------------------------------
// Finding 1: PhysicalAnimation drive target must compensate the bind rotation stored in the anchors.
void testSkeletalDriveAtBindPose() {
    auto cfg = singleThreadConfig();
    cfg.gravity = cyskalyr::Vec3::zero();
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    const cyskalyr::Quat qRoot = cyskalyr::Quat::fromAxisAngle(cyskalyr::normalize(cyskalyr::Vec3{1.0f, 0.3f, 0.2f}), 0.7f);
    const cyskalyr::Quat qChild = cyskalyr::normalizeOr(qRoot * cyskalyr::Quat::fromAxisAngle(cyskalyr::normalize(cyskalyr::Vec3{0.4f, 0.0f, 1.0f}), 0.55f), cyskalyr::Quat::identity(), 1e-6f);
    const cyskalyr::WorldRigidTransform rootBind{{0.0, 0.0, 200.0}, qRoot};
    const cyskalyr::WorldRigidTransform childBind{cyskalyr::transformPoint(rootBind, cyskalyr::Vec3{0.0f, 0.0f, 50.0f}), qChild};

    cyphys::SkeletalPhysicsAsset asset;
    asset.bones.resize(2);
    asset.bones[0].name = "Root";
    asset.bones[0].shape = std::make_shared<cyphys::SphereShape>(10.0f);
    asset.bones[0].bindWorldTransform = rootBind;
    asset.bones[1].name = "Child";
    asset.bones[1].parentIndex = 0;
    asset.bones[1].shape = std::make_shared<cyphys::CapsuleShape>(6.0f, 15.0f);
    asset.bones[1].shapeLocalOffset.translation = {0.0f, 0.0f, 20.0f};
    asset.bones[1].bindWorldTransform = childBind;
    // CyprismeBridge convention: parentAnchor = child bind pose in parent bone space (incl. rotation R),
    // both anchors carrying the same joint frame rotation (twist axis along the child bone's +Y).
    asset.bones[1].parentAnchor = cyskalyr::RigidTransform{
        cyskalyr::inverseTransformPoint(rootBind, childBind.translation),
        cyskalyr::normalizeOr((cyskalyr::conjugate(qRoot) * qChild) * kTwistAlongY, cyskalyr::Quat::identity(), 1e-6f),
    };
    asset.bones[1].childAnchor = cyskalyr::RigidTransform{cyskalyr::Vec3::zero(), kTwistAlongY};

    cyphys::SkeletalPhysicsInstance skel(world, joints);
    CHECK(skel.instantiate(asset, cyskalyr::WorldRigidTransform::identity(), cyphys::SkeletalBodyMode::Kinematic));
    // Root stays animated (kinematic), child is driven by the joint motor toward the animated pose.
    skel.setBranchMode(1, cyphys::SkeletalBodyMode::PhysicalAnimation);
    CHECK(skel.boneMode(0) == cyphys::SkeletalBodyMode::Kinematic);
    std::vector<cyskalyr::WorldRigidTransform> pose{rootBind, childBind};

    float maxDrift = 0.0f;
    for (int f = 0; f < 180; ++f) {
        skel.syncFromAnimationPose(pose, kDt);
        world.step(kDt);
        const cyskalyr::Quat rootNow = skel.boneWorldTransform(0).rotation;
        const cyskalyr::Quat childNow = skel.boneWorldTransform(1).rotation;
        // Relative pose child vs root must stay at the bind relative rotation.
        const cyskalyr::Quat relNow = cyskalyr::conjugate(rootNow) * childNow;
        const cyskalyr::Quat relBind = cyskalyr::conjugate(qRoot) * qChild;
        maxDrift = (cyskalyr::max)(maxDrift, rotationAngleBetween(relNow, relBind));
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
    asset.bones[0].shape = std::make_shared<cyphys::SphereShape>(4.0f);
    asset.bones[0].shapeLocalOffset.translation = {0.0f, 5.0f, 0.0f};
    asset.bones[0].bindWorldTransform.translation = {0.0, 0.0, 100.0};

    cyphys::SkeletalPhysicsInstance skel(world, joints);
    CHECK(skel.instantiate(asset));

    std::vector<cyskalyr::WorldRigidTransform> pose(1);
    double maxPosErr = 0.0;
    float maxRotErr = 0.0f;
    bool rayHitEveryFrame = true;
    for (int f = 1; f <= 40; ++f) {
        const double t = static_cast<double>(f) * static_cast<double>(kDt);
        // Fast swing: 2500 cm/s along Y plus a vertical sine, spinning 9 rad/s about a tilted axis.
        pose[0].translation = {0.0, 2500.0 * t, 100.0 + 30.0 * static_cast<double>(cyskalyr::sin(static_cast<float>(t * 6.0)))};
        pose[0].rotation = cyskalyr::Quat::fromAxisAngle(cyskalyr::normalize(cyskalyr::Vec3{0.3f, 0.2f, 1.0f}), static_cast<float>(9.0 * t));
        skel.syncFromAnimationPose(pose, kDt);
        world.step(kDt);

        const cyskalyr::WorldRigidTransform bone = skel.boneWorldTransform(0);
        maxPosErr = (std::max)(maxPosErr, cyskalyr::length(bone.translation - pose[0].translation));
        maxRotErr = (cyskalyr::max)(maxRotErr, rotationAngleBetween(bone.rotation, pose[0].rotation));

        // The hitbox must be where the animation is *now* (not one frame ahead).
        const cyskalyr::DVec3 hitboxCenter = cyskalyr::transformPoint(pose[0], cyskalyr::Vec3{0.0f, 5.0f, 0.0f});
        cyphys::QueryFilter qf{};
        cyphys::RaycastHit hit{};
        const bool got = world.queries().raycast(hitboxCenter + cyskalyr::DVec3{-100.0, 0.0, 0.0}, {1.0f, 0.0f, 0.0f}, 200.0f, qf, hit);
        if (!got || skel.findBoneByBody(hit.bodyId) != 0) rayHitEveryFrame = false;
    }
    CHECK(maxPosErr < 0.1);
    CHECK(maxRotErr < 5e-3f);
    CHECK(rayHitEveryFrame);
    CHECK(skel.isFinite());
}

// Finding 9 (skeletal): two characters on the same channel collide; adjacent bones are excluded.
void testSkeletalInstancesCollide() {
    auto cfg = singleThreadConfig();
    cfg.gravity = cyskalyr::Vec3::zero();
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    auto makeAsset = [](double y) {
        cyphys::SkeletalPhysicsAsset a;
        a.bones.resize(2);
        a.bones[0].shape = std::make_shared<cyphys::SphereShape>(20.0f);
        a.bones[0].bindWorldTransform.translation = {0.0, y, 100.0};
        a.bones[1].parentIndex = 0;
        a.bones[1].shape = std::make_shared<cyphys::SphereShape>(20.0f);
        a.bones[1].bindWorldTransform.translation = {0.0, y, 135.0};
        a.bones[1].parentAnchor = cyskalyr::RigidTransform{{0.0f, 0.0f, 17.5f}, kTwistAlongY};
        a.bones[1].childAnchor = cyskalyr::RigidTransform{{0.0f, 0.0f, -17.5f}, kTwistAlongY};
        a.bones[1].maxDriveTorque = 0.0f;
        return a;
    };

    cyphys::SkeletalPhysicsInstance left(world, joints);
    cyphys::SkeletalPhysicsInstance right(world, joints);
    CHECK(left.instantiate(makeAsset(-100.0), cyskalyr::WorldRigidTransform::identity(), cyphys::SkeletalBodyMode::Dynamic));
    CHECK(right.instantiate(makeAsset(100.0), cyskalyr::WorldRigidTransform::identity(), cyphys::SkeletalBodyMode::Dynamic));
    CHECK(world.isCollisionExcluded(left.boneBody(0), left.boneBody(1)));
    CHECK(!world.isCollisionExcluded(left.boneBody(0), right.boneBody(0)));

    for (size_t b = 0; b < 2; ++b) {
        world.setBodyLinearVelocity(left.boneBody(b), {0.0f, 300.0f, 0.0f});
        world.setBodyLinearVelocity(right.boneBody(b), {0.0f, -300.0f, 0.0f});
    }
    for (int f = 0; f < 90; ++f) world.step(kDt);
    CHECK(left.isFinite() && right.isFinite());
    // Bodies of the two characters bounced off each other instead of passing through.
    CHECK(world.getBodyTransform(left.boneBody(0)).translation.y < world.getBodyTransform(right.boneBody(0)).translation.y);
    CHECK(world.getBodyTransform(left.boneBody(1)).translation.y < world.getBodyTransform(right.boneBody(1)).translation.y);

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
    boxDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{150.0f, 150.0f, 25.0f});
    boxDesc.transform.translation = {0.0, 0.0, 0.0};
    boxDesc.massOverride = 4.0f;
    boxDesc.gravityFactor = 0.0f; // only the cloth is pulled by gravity
    boxDesc.linearDamping = 0.0f;
    boxDesc.angularDamping = 0.0f;
    boxDesc.allowSleep = false;
    const cyphys::BodyId box = world.createBody(boxDesc);

    cyphys::XpbdSettings s{};
    s.damping = 0.0f; // no momentum leak into "air drag"
    cyphys::XpbdSoftBody cloth({-105.0, -105.0, 40.0}, s);
    const float particleMass = 0.05f;
    cloth.buildClothGrid(8, 8, 30.0f, particleMass, 0.0001f, 0.01f, false);
    const float clothMass = particleMass * static_cast<float>(cloth.particles().size());

    const int frames = 60;
    for (int f = 0; f < frames; ++f) {
        cloth.step(world, kDt);
        world.step(kDt);
    }
    CHECK(cloth.allFinite());

    // Total momentum must equal the gravity impulse received by the cloth: m_c * g * T.
    const float boxMass = 4.0f;
    const cyskalyr::Vec3 boxV = world.getBodyLinearVelocity(box);
    float clothMomZ = 0.0f;
    for (const auto& p : cloth.particles()) clothMomZ += particleMass * p.velocity.z;
    const float totalMomZ = boxMass * boxV.z + clothMomZ;
    const float expectedMomZ = -clothMass * 981.0f * kDt * static_cast<float>(frames);
    CHECK(cyskalyr::abs(totalMomZ - expectedMomZ) < 0.05f * cyskalyr::abs(expectedMomZ));
    // The box was actually dragged down by the cloth weight (about m_c/(m_c+m_b) * g once resting).
    CHECK(boxV.z < -0.5f * (clothMass / (clothMass + boxMass)) * 981.0f * 0.5f);
    // The cloth rests on top of the box (not tunnelled through).
    const double boxTop = world.getBodyTransform(box).translation.z + 25.0;
    CHECK(cloth.particleWorldPosition(27).z > boxTop - 2.0);
}

float maxStretch(const cyphys::XpbdSoftBody& sb) {
    float m = 0.0f;
    for (const auto& c : sb.distanceConstraints()) {
        const float d = cyskalyr::length(sb.particles()[c.j].position - sb.particles()[c.i].position);
        m = (cyskalyr::max)(m, d / c.restLength - 1.0f);
    }
    return m;
}

// Finding 4: a cape hard-pinned to a body behaves like a cape with infinite-mass pins (no extra stretch).
void testHardPinnedCapeStretch() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc barDesc;
    barDesc.motionType = cyphys::MotionType::Kinematic;
    barDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{5.0f, 150.0f, 5.0f});
    barDesc.transform.translation = {0.0, 0.0, 300.0};
    const cyphys::BodyId bar = world.createBody(barDesc);

    const uint32_t cols = 10;
    const float spacing = 15.0f;
    // Reference: top row pinned with invMass = 0.
    cyphys::XpbdSoftBody reference({20.0, -67.5, 290.0});
    reference.buildClothGrid(cols, 12, spacing, 0.1f, 0.0005f, 0.01f, true);
    // Cape: same cloth, top row has mass but is hard-attached to the bar.
    cyphys::XpbdSoftBody cape({20.0, -67.5, 290.0});
    cape.buildClothGrid(cols, 12, spacing, 0.1f, 0.0005f, 0.01f, false);
    for (uint32_t c = 0; c < cols; ++c) {
        const cyskalyr::Vec3 anchor{20.0f, -67.5f + static_cast<float>(c) * spacing, -10.0f};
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
    const auto anchorWorld = cyskalyr::transformPoint(world.getBodyTransform(bar), cyskalyr::Vec3{20.0f, -67.5f, -10.0f});
    CHECK(cyskalyr::length(cape.particleWorldPosition(0) - anchorWorld) < 1e-2);
}

// Optimisation: candidate caching must keep collisions working against bodies far apart.
void testSoftBodyBroadPhaseCandidates() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, 0.0, -100.0}, {2000.0f, 2000.0f, 100.0f});
    // Many unrelated bodies far away (must not be visited, nor change the result).
    for (int i = 0; i < 50; ++i) {
        addStaticBox(world, {10000.0, 10000.0 + 300.0 * i, 500.0}, {50.0f, 50.0f, 50.0f});
    }
    cyphys::XpbdSoftBody rope({0.0, 0.0, 100.0});
    rope.buildRope({0.0f, 0.0f, 0.0f}, {0.0f, 100.0f, 0.0f}, 10, 0.05f, 0.0001f, false);
    for (int f = 0; f < 120; ++f) {
        rope.step(world, kDt);
        world.step(kDt);
    }
    CHECK(rope.allFinite());
    // Rope lies on the floor (z ~ particleRadius), not below.
    for (size_t i = 0; i < rope.particles().size(); ++i) {
        const double z = rope.particleWorldPosition(i).z;
        CHECK(z > -1.0 && z < 10.0);
    }
}

// Optimisation: the soft-body step (candidate caching, solve inverse masses) and the surface refit do not
// allocate in steady state.
void testSoftBodyZeroAllocSteadyState() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, 0.0, -100.0}, {2000.0f, 2000.0f, 100.0f});
    cyphys::BodyDesc ballDesc;
    ballDesc.motionType = cyphys::MotionType::Dynamic;
    ballDesc.shape = std::make_shared<cyphys::SphereShape>(30.0f);
    ballDesc.transform.translation = {60.0, 60.0, 30.0};
    (void)world.createBody(ballDesc);

    cyphys::XpbdSoftBody jelly({0.0, 0.0, 0.0});
    jelly.buildTetrahedralBox({0.0f, 0.0f, 120.0f}, {80.0f, 80.0f, 80.0f}, 2, 2, 2, 2.0f, 0.0005f, 1.0e4f);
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
    cs.radius = 35.0f;
    cs.halfHeight = 55.0f;
    cs.stepUpHeight = 35.0f;
    return cs;
}

// Finding 5: climb 30 cm stairs at walking speed.
void testCharacterClimbsStairs() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, 0.0, -100.0}, {4000.0f, 4000.0f, 100.0f});
    const int steps = 5;
    const double rise = 30.0;
    const double tread = 60.0;
    for (int i = 0; i < steps; ++i) {
        // Solid steps from the floor up to (i+1)*rise, starting at y = 100 + i*tread.
        const double top = rise * static_cast<double>(i + 1);
        const double y0 = 100.0 + tread * static_cast<double>(i);
        const double len = 2000.0 - y0;
        addStaticBox(world, {0.0, y0 + 0.5 * len, 0.5 * top}, {200.0f, static_cast<float>(0.5 * len), static_cast<float>(0.5 * top)});
    }

    cyphys::CharacterController character(world, {0.0, 0.0, 92.0}, defaultCharacter());
    for (int f = 0; f < 360; ++f) {
        character.update({0.0f, 150.0f, 0.0f}, kDt);
        world.step(kDt);
    }
    const double topZ = rise * steps;
    CHECK(character.position().y > 100.0 + tread * (steps - 1) + 50.0);
    CHECK(character.position().z > topZ + 85.0);
    CHECK(character.isGrounded());
}

// Finding 6: depenetration when a body ends up inside the capsule.
void testCharacterDepenetration() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, 0.0, -100.0}, {4000.0f, 4000.0f, 100.0f});

    cyphys::CharacterController character(world, {0.0, 0.0, 92.0}, defaultCharacter());
    for (int f = 0; f < 5; ++f) {
        character.update({0.0f, 0.0f, 0.0f}, kDt);
        world.step(kDt);
    }
    CHECK(character.isGrounded());

    // A wall appears 15 cm inside the capsule (+Y side).
    addStaticBox(world, {0.0, 20.0 + 100.0, 100.0}, {300.0f, 100.0f, 100.0f});
    for (int f = 0; f < 40; ++f) {
        character.update({200.0f, 0.0f, 0.0f}, kDt); // walk along the wall
        world.step(kDt);
    }
    // Pushed out of the wall (capsule surface at or left of y = 20) and not stuck.
    CHECK(character.position().y < 20.0 - 35.0 + 1.0);
    CHECK(character.position().x > 100.0);
    CHECK(character.isGrounded());
    CHECK(character.position().z > 85.0 && character.position().z < 100.0);
}

// Finding 7: walking down a 30 degree slope stays grounded.
void testCharacterDescendsSlope() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    const float angle = 0.5235988f; // 30 deg
    // Ramp rising toward +Y: top face normal (0, -sin, cos).
    addStaticBox(world, {0.0, 0.0, 0.0}, {300.0f, 1000.0f, 50.0f}, cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitX(), angle));
    const cyskalyr::Vec3 n{0.0f, -cyskalyr::sin(angle), cyskalyr::cos(angle)};
    const auto surfaceZ = [&](double y) {
        // Plane n.p = 50 (top face at distance 50 cm from the box centre).
        return (50.0 - static_cast<double>(n.y) * y) / static_cast<double>(n.z);
    };
    const cyphys::CharacterSettings cs = defaultCharacter();
    const double y0 = 400.0;
    // Bottom sphere centre at distance radius from the plane, capsule centre halfHeight above it.
    const cyskalyr::DVec3 start{
        0.0,
        y0 + static_cast<double>(n.y * (cs.radius + 3.0f)),
        surfaceZ(y0) + static_cast<double>(n.z * (cs.radius + 3.0f) + cs.halfHeight),
    };
    cyphys::CharacterController character(world, start, cs);
    int airFrames = 0;
    for (int f = 0; f < 90; ++f) {
        character.update({0.0f, -300.0f, 0.0f}, kDt);
        world.step(kDt);
        if (f >= 3 && !character.isGrounded()) ++airFrames;
    }
    CHECK(airFrames == 0);
    CHECK(character.position().y < y0 - 350.0);
    // Still hugging the surface.
    const double expectedZ = surfaceZ(character.position().y + static_cast<double>(-n.y * cs.radius))
        + static_cast<double>(n.z * cs.radius + cs.halfHeight);
    CHECK(std::fabs(character.position().z - expectedZ) < 10.0);
}

// ---------------------------------------------------------------------------------------------
struct VehicleRig {
    cyphys::BodyId chassis;
    cyphys::VehicleDesc desc;
};

VehicleRig makeVehicle(cyphys::PhysicsWorld& world, double z = 90.0) {
    VehicleRig rig;
    cyphys::BodyDesc chassisDesc;
    chassisDesc.motionType = cyphys::MotionType::Dynamic;
    chassisDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{200.0f, 90.0f, 35.0f});
    chassisDesc.transform.translation = {0.0, 0.0, z};
    chassisDesc.massOverride = 1200.0f;
    chassisDesc.allowSleep = false;
    rig.chassis = world.createBody(chassisDesc);
    rig.desc.chassisBody = rig.chassis;
    const cyskalyr::Vec3 attach[4] = {
        {130.0f, -85.0f, -20.0f}, {130.0f, 85.0f, -20.0f}, {-130.0f, -85.0f, -20.0f}, {-130.0f, 85.0f, -20.0f},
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
    cfg.gravity = {-981.0f * cyskalyr::sin(slope), 0.0f, -981.0f * cyskalyr::cos(slope)};
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, 0.0, -100.0}, {20000.0f, 20000.0f, 100.0f});
    VehicleRig rig = makeVehicle(world);
    cyphys::VehicleController vehicle(world, rig.desc);
    cyphys::VehicleInput inp{};
    inp.handbrake = true;
    double xAt1s = 0.0;
    for (int f = 0; f < 240; ++f) {
        vehicle.update(inp, kDt);
        world.step(kDt);
        if (f == 59) xAt1s = world.getBodyTransform(rig.chassis).translation.x;
    }
    const double xEnd = world.getBodyTransform(rig.chassis).translation.x;
    CHECK(std::fabs(xEnd - xAt1s) < 3.0);
    CHECK(cyskalyr::abs(vehicle.forwardSpeed()) < 2.0f);
}

// Finding 8b: braking from speed stops without oscillating around zero; reverse throttle drives backwards.
void testVehicleBrakeAndReverse() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, 0.0, -100.0}, {30000.0f, 30000.0f, 100.0f});
    VehicleRig rig = makeVehicle(world);
    cyphys::VehicleController vehicle(world, rig.desc);

    cyphys::VehicleInput inp{};
    inp.throttle = 1.0f;
    for (int f = 0; f < 150; ++f) {
        vehicle.update(inp, kDt);
        world.step(kDt);
    }
    CHECK(vehicle.forwardSpeed() > 500.0f);

    inp.throttle = 0.0f;
    inp.brake = 1.0f;
    float prevSpeed = vehicle.forwardSpeed();
    bool monotonic = true;
    double maxX = -1e30;
    for (int f = 0; f < 240; ++f) {
        vehicle.update(inp, kDt);
        world.step(kDt);
        const float v = vehicle.forwardSpeed();
        if (v > 30.0f && v > prevSpeed + 5.0f) monotonic = false; // constant deceleration while rolling
        prevSpeed = v;
        maxX = (std::max)(maxX, world.getBodyTransform(rig.chassis).translation.x);
    }
    CHECK(monotonic);
    // Never pushed into reverse by the brake: after stopping, only the suspension pitch rebound moves the
    // chassis centre (a few centimetres), the tire contacts hold.
    CHECK(world.getBodyTransform(rig.chassis).translation.x > maxX - 6.0);
    CHECK(cyskalyr::abs(vehicle.forwardSpeed()) < 2.0f); // stopped and held

    inp.brake = 0.0f;
    inp.throttle = -0.8f;
    for (int f = 0; f < 120; ++f) {
        vehicle.update(inp, kDt);
        world.step(kDt);
    }
    CHECK(vehicle.forwardSpeed() < -200.0f);
    CHECK(cyskalyr::isFinite(world.getBodyTransform(rig.chassis).translation));
}

// Finding 8c: no damping spike on the first suspension contact frame.
void testVehicleFirstContactNoSpike() {
    auto cfg = singleThreadConfig();
    cyphys::PhysicsWorld world(cfg);
    addStaticBox(world, {0.0, 0.0, -100.0}, {5000.0f, 5000.0f, 100.0f});
    VehicleRig rig = makeVehicle(world, 160.0); // dropped from above the suspension reach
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
                const float springOnly = (cyskalyr::min)(
                    rig.desc.wheels[i].suspensionStiffness * states[i].compression, rig.desc.wheels[i].maxSuspensionForce);
                CHECK(cyskalyr::abs(states[i].suspensionForce - springOnly) <= 1e-3f * springOnly + 0.1f);
            }
            wasInContact[i] = states[i].inContact;
        }
        world.step(kDt);
    }
    CHECK(firstContacts >= 4);
}

// ---------------------------------------------------------------------------------------------
std::vector<cyphys::RagdollBoneDesc> makeRagdollBones(double y) {
    std::vector<cyphys::RagdollBoneDesc> bones(2);
    bones[0].name = "Pelvis";
    bones[0].shape = std::make_shared<cyphys::SphereShape>(20.0f);
    bones[0].initialTransform.translation = {0.0, y, 100.0};
    bones[0].maxDriveTorque = 0.0f;
    bones[1].name = "Chest";
    bones[1].parentIndex = 0;
    bones[1].shape = std::make_shared<cyphys::SphereShape>(20.0f);
    bones[1].initialTransform.translation = {0.0, y, 135.0};
    bones[1].parentAnchor = cyskalyr::RigidTransform{{0.0f, 0.0f, 17.5f}, kTwistAlongY};
    bones[1].childAnchor = cyskalyr::RigidTransform{{0.0f, 0.0f, -17.5f}, kTwistAlongY};
    bones[1].maxDriveTorque = 0.0f;
    return bones;
}

// Finding 9: two ragdolls collide; Ragdoll is RAII + movable; FractureCluster rebuild does not leak.
void testRagdollsCollideAndOwnership() {
    auto cfg = singleThreadConfig();
    cfg.gravity = cyskalyr::Vec3::zero();
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    cyphys::Ragdoll a(world, joints);
    cyphys::Ragdoll b(world, joints);
    CHECK(a.build(makeRagdollBones(-100.0)));
    CHECK(b.build(makeRagdollBones(100.0)));
    CHECK(world.isCollisionExcluded(a.boneBody(0), a.boneBody(1)));
    CHECK(!world.isCollisionExcluded(a.boneBody(0), b.boneBody(0)));
    for (size_t i = 0; i < 2; ++i) {
        world.setBodyLinearVelocity(a.boneBody(i), {0.0f, 300.0f, 0.0f});
        world.setBodyLinearVelocity(b.boneBody(i), {0.0f, -300.0f, 0.0f});
    }
    for (int f = 0; f < 90; ++f) world.step(kDt);
    CHECK(a.isFinite() && b.isFinite());
    CHECK(a.boneTransform(0).translation.y < b.boneTransform(0).translation.y);
    CHECK(a.boneTransform(1).translation.y < b.boneTransform(1).translation.y);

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
        wall.buildBoxGrid({0.0, 500.0, 50.0}, 1, 2, 2, {25.0f, 25.0f, 25.0f}, 1.0f, 1e8f, 1e10f);
        const std::vector<cyphys::BodyId> firstChunks = wall.chunks();
        CHECK(firstChunks.size() == 4);
        wall.buildBoxGrid({0.0, 500.0, 50.0}, 1, 3, 1, {25.0f, 25.0f, 25.0f}, 1.0f, 1e8f, 1e10f);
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
