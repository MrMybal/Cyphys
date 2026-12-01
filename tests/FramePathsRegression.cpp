// Paths that no fingerprint covers, measured against an f64 reference: the conversions of a moving local grid
// (localToWorld / worldToLocal round trip, near the grid's centre and 10 000 km away from it), the bone poses of
// a skeleton placed at its bind pose, and the joint frames of that skeleton (a skeleton at its bind pose, without
// gravity, must not move). Every deviation is printed; the checks fail far below the errors a wrong frame
// composition gives (metres at 10 000 km).
#include "cyphys/Cyphys.h"

#include <cyskalyr/core/Math.h>
#include <cyskalyr/linear/Quat.h>
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <cstdio>
#include <memory>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::printf("[FAIL] FramePathsRegression.cpp:%d -> %s\n", line, expr);
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

using cyskalyr::DVec3;
using cyskalyr::Quat;
using cyskalyr::Vec3;
using cyskalyr::WorldRigidTransform;

/// Rotation of `angle` radians about the unit vector along `axis`.
Quat rotation(const Vec3& axis, float angle) {
    return Quat::fromAxisAngle(cyskalyr::normalize(axis), angle);
}

/// Angle between two rotations, computed in f64 (f32 acos cannot resolve micro-radians).
double angleBetween(const Quat& a, const Quat& b) {
    const cyskalyr::DQuat d = cyskalyr::DQuat(a) * cyskalyr::conjugate(cyskalyr::DQuat(b));
    const double s = cyskalyr::length(DVec3{d.x, d.y, d.z});
    return 2.0 * cyskalyr::asin((cyskalyr::min)(s, 1.0));
}

/// `parent * local` computed entirely in f64 with the parent's rotation brought to unit length in f64: the
/// reference the f64 paths are compared with.
WorldRigidTransform referenceCompose(const WorldRigidTransform& parent, const DVec3& localTranslation,
                                     const Quat& localRotation) {
    const cyskalyr::DQuat q = cyskalyr::normalize(cyskalyr::DQuat(parent.rotation));
    return {parent.translation + cyskalyr::rotate(q, localTranslation),
            cyskalyr::normalize(parent.rotation * localRotation)};
}

// ---------------------------------------------------------------------------------------------------------
// 1. Local grid: localToWorld against the f64 reference, and the worldToLocal round trip.
// ---------------------------------------------------------------------------------------------------------
void gridRoundTrip() {
    cyphys::LocalGridConfig cfg;
    cfg.initialTransform = {DVec3{5.0e12, 1.0e13, -2.5e12}, rotation({0.3f, -0.8f, 0.5f}, 2.1f)}; // 10^8 km out
    cyphys::LocalPhysicsGrid grid(cfg);
    const WorldRigidTransform& gridPose = grid.gridTransform();

    struct Case {
        const char* name;
        DVec3 local;
        Quat rot;
    };
    const Case cases[] = {
        {"1 m from the centre", DVec3{60.0, -70.0, 25.0}, rotation({1.0f, 0.2f, 0.1f}, 0.7f)},
        {"10 000 km from the centre", DVec3{6.0e8, -7.0e8, 3.6e8}, rotation({0.1f, 1.0f, -0.4f}, -1.3f)},
    };
    for (const Case& c : cases) {
        const WorldRigidTransform local{c.local, c.rot};
        const WorldRigidTransform world = grid.localToWorld(local);
        const WorldRigidTransform back = grid.worldToLocal(world);
        const WorldRigidTransform ref = referenceCompose(gridPose, c.local, c.rot);
        const double forwardError = cyskalyr::length(world.translation - ref.translation);
        const double forwardAngle = angleBetween(world.rotation, ref.rotation);
        const double roundTripError = cyskalyr::length(back.translation - c.local);
        const double roundTripAngle = angleBetween(back.rotation, c.rot);
        std::printf("grid, %-26s localToWorld %.3e cm %.3e rad | round trip %.3e cm %.3e rad\n", c.name,
                    forwardError, forwardAngle, roundTripError, roundTripAngle);
        // One f64 spacing at 10^13 cm is 0.002 cm: a few of them, far below a wrong composition.
        CHECK(forwardError < 0.01);
        CHECK(roundTripError < 0.01);
        CHECK(forwardAngle < 1e-6);
        CHECK(roundTripAngle < 1e-6);
    }
}

// ---------------------------------------------------------------------------------------------------------
// 2. and 3. Skeleton at its bind pose: bone poses against the f64 reference, then joint frames (no drift).
// ---------------------------------------------------------------------------------------------------------
cyphys::SkeletalPhysicsAsset makeAsset() {
    cyphys::SkeletalPhysicsAsset asset;
    asset.bones.resize(4);
    // Bind poses in the space of the root (model space), cm. The limbs are tilted so that no frame is the identity.
    const WorldRigidTransform binds[4] = {
        {DVec3{0.0, 0.0, 100.0}, rotation({0.0f, 0.0f, 1.0f}, 0.4f)},
        {DVec3{3.0, 1.0, 145.0}, rotation({1.0f, 0.3f, 0.0f}, 0.25f)},
        {DVec3{4.0, 2.0, 180.0}, rotation({0.2f, 1.0f, 0.1f}, -0.3f)},
        {DVec3{0.0, 22.0, 132.0}, rotation({1.0f, 0.0f, 0.2f}, 1.2f)},
    };
    const int parents[4] = {-1, 0, 1, 1};
    for (size_t i = 0; i < 4; ++i) {
        auto& b = asset.bones[i];
        b.name = "bone" + std::to_string(i);
        b.parentIndex = parents[i];
        b.shape = std::make_shared<cyphys::CapsuleShape>(8.0f, 12.0f);
        // Shape centred 12 cm along the bone, turned so that the capsule follows the limb.
        b.shapeLocalOffset = {Vec3{2.0f, -1.0f, 12.0f}, rotation({0.3f, 1.0f, 0.0f}, 0.2f)};
        b.bindWorldTransform = binds[i];
        b.mass = 5.0f;
        if (parents[i] >= 0) {
            // The bridge's convention: the joint frames coincide at the bind pose.
            b.parentAnchor = cyskalyr::normalized(cyskalyr::relativeTo(binds[i], binds[parents[i]]));
            b.childAnchor = cyskalyr::RigidTransform::identity();
        }
    }
    return asset;
}

void skeleton(const char* name, const WorldRigidTransform& root) {
    cyphys::PhysicsWorldConfig cfg;
    cfg.workerThreads = 1;
    cfg.gravity = Vec3::zero();
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);
    const cyphys::SkeletalPhysicsAsset asset = makeAsset();
    cyphys::SkeletalPhysicsInstance skel(world, joints);
    CHECK(skel.instantiate(asset, root, cyphys::SkeletalBodyMode::Dynamic));

    std::vector<WorldRigidTransform> bones;
    skel.readBackBoneTransforms(bones);
    CHECK(bones.size() == asset.bones.size());
    double bindError = 0.0;
    double bindAngle = 0.0;
    for (size_t i = 0; i < bones.size(); ++i) {
        const WorldRigidTransform ref = referenceCompose(root, asset.bones[i].bindWorldTransform.translation,
                                                         asset.bones[i].bindWorldTransform.rotation);
        bindError = (cyskalyr::max)(bindError, cyskalyr::length(bones[i].translation - ref.translation));
        bindAngle = (cyskalyr::max)(bindAngle, angleBetween(bones[i].rotation, ref.rotation));
    }

    // At the bind pose every joint is satisfied: without gravity, nothing may move.
    constexpr float dt = 1.0f / 60.0f;
    for (int f = 0; f < 60; ++f) world.step(dt);
    std::vector<WorldRigidTransform> after;
    skel.readBackBoneTransforms(after);
    double drift = 0.0;
    double driftAngle = 0.0;
    for (size_t i = 0; i < after.size(); ++i) {
        drift = (cyskalyr::max)(drift, cyskalyr::length(after[i].translation - bones[i].translation));
        driftAngle = (cyskalyr::max)(driftAngle, angleBetween(after[i].rotation, bones[i].rotation));
    }
    std::printf("skeleton, %-26s bind pose %.3e cm %.3e rad | joints, drift after 1 s %.3e cm %.3e rad\n", name,
                bindError, bindAngle, drift, driftAngle);
    CHECK(bindError < 1e-3);
    CHECK(bindAngle < 1e-6);
    CHECK(drift < 1e-2);
    CHECK(driftAngle < 1e-4);
}

} // namespace

int main() {
    gridRoundTrip();
    skeleton("near the origin", {DVec3{30.0, -40.0, 0.0}, rotation({0.0f, 0.0f, 1.0f}, 0.9f)});
    skeleton("10 000 km from the origin", {DVec3{6.0e8, -7.0e8, 3.6e8}, rotation({0.2f, 0.1f, 1.0f}, -2.2f)});
    if (gFailures == 0) {
        std::printf("cyphys_frame_paths_regression: OK\n");
        return 0;
    }
    std::printf("cyphys_frame_paths_regression: %d failure(s)\n", gFailures);
    return 1;
}
