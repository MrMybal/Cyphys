#include <CyInsightLib/Macros.hpp>
#include "cyphys/systems/SkeletalPhysics.h"
#include "cyphys/collision/Primitives.h"
#include "world/StateLists.h"
#include "core/Timestep.h"

#include <cmath>

namespace cyphys {

namespace {

cyskalyr::Vec3 computeAngularVelocityBetween(const cyskalyr::Quat& qPrev, const cyskalyr::Quat& qCur, float dt) noexcept {
    if (!isTimestep(dt)) return cyskalyr::Vec3::zero();
    const cyskalyr::Quat dq = cyskalyr::normalizeOr(qCur * cyskalyr::conjugate(qPrev), cyskalyr::Quat::identity(), 1e-6f);
    return cyskalyr::rotationVector(dq) * (1.0f / dt); // shortest way
}

} // namespace

SkeletalPhysicsInstance::SkeletalPhysicsInstance(PhysicsWorld& world, JointManager& joints)
    : world_(world), joints_(joints) {}

SkeletalPhysicsInstance::~SkeletalPhysicsInstance() {
    destroy();
}

cyskalyr::WorldRigidTransform SkeletalPhysicsInstance::boneToBodyTransform(size_t idx, const cyskalyr::WorldRigidTransform& boneWorldTf) const noexcept {
    return cyskalyr::normalized(boneWorldTf * asset_.bones[idx].shapeLocalOffset);
}

cyskalyr::WorldRigidTransform SkeletalPhysicsInstance::bodyToBoneTransform(size_t idx, const cyskalyr::WorldRigidTransform& bodyWorldTf) const noexcept {
    return cyskalyr::normalized(bodyWorldTf * cyskalyr::inverse(asset_.bones[idx].shapeLocalOffset));
}

bool SkeletalPhysicsInstance::instantiate(
    const SkeletalPhysicsAsset& asset,
    const cyskalyr::WorldRigidTransform& rootWorldTransform,
    SkeletalBodyMode initialMode,
    CollisionChannel selfChannel) {
    destroy();
    if (asset.bones.empty()) {
        return false;
    }

    asset_ = asset;
    const size_t n = asset_.bones.size();
    boneBodies_.resize(n, BodyId::invalid());
    boneJoints_.resize(n, ConstraintId::invalid());
    boneModes_.assign(n, initialMode);
    lastBodyTransforms_.resize(n, cyskalyr::WorldRigidTransform::identity());
    lastLinearVelocities_.assign(n, cyskalyr::Vec3::zero());
    lastAngularVelocities_.assign(n, cyskalyr::Vec3::zero());
    bodyToBone_.reserve(n);
    std::vector<cyskalyr::DAabb> bindBounds(n, cyskalyr::DAabb::empty());

    const MotionType initMotion = (initialMode == SkeletalBodyMode::Kinematic)
        ? MotionType::Kinematic : MotionType::Dynamic;

    // The root is a frame for the bind poses (f64 translations, possibly far from it): rotation widened once.
    const cyskalyr::DRigidTransform rootFrame = rootWorldTransform.widened();
    for (size_t i = 0; i < n; ++i) {
        const auto& b = asset_.bones[i];
        const cyskalyr::WorldRigidTransform boneWorld =
            cyskalyr::normalizedOr(rootFrame * b.bindWorldTransform, cyskalyr::Quat::identity(), 1e-6f);
        const cyskalyr::WorldRigidTransform bodyTf = boneToBodyTransform(i, boneWorld);

        BodyDesc bd{};
        bd.motionType = initMotion;
        bd.transform = bodyTf;
        bd.shape = b.shape ? b.shape : std::make_shared<SphereShape>(8.0f); // cm
        bd.massOverride = (cyskalyr::max)(b.mass, 0.1f);
        bd.linearDamping = 0.08f;
        bd.angularDamping = 0.12f;
        bd.allowSleep = true;
        // The channel blocks itself so that different characters collide with each other; collisions inside
        // this skeleton are filtered per pair below.
        bd.filter.channel = selfChannel;
        bd.filter.blockMask = kAllChannelsMask;
        bd.userData = static_cast<uint64_t>(i) | (static_cast<uint64_t>(b.hitboxTag) << 16);

        const BodyId bid = world_.createBody(bd);
        boneBodies_[i] = bid;
        lastBodyTransforms_[i] = bodyTf;
        bodyToBone_[bid.packed()] = static_cast<int32_t>(i);
        bindBounds[i] = cyskalyr::transformed(bodyTf, bd.shape->localBounds());
    }

    // Intra-skeleton collision filtering: parent/child pairs never collide (their shapes meet at the joint),
    // nor do pairs already interpenetrating at bind pose (e.g. thighs under the pelvis), which would otherwise
    // explode apart. With disableSelfCollision every intra-skeleton pair is excluded.
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            const bool adjacent = asset_.bones[i].parentIndex == static_cast<int32_t>(j)
                || asset_.bones[j].parentIndex == static_cast<int32_t>(i);
            if (asset_.disableSelfCollision || adjacent || cyskalyr::overlaps(bindBounds[i], bindBounds[j])) {
                world_.addCollisionExclusion(boneBodies_[i], boneBodies_[j]);
                exclusions_.emplace_back(boneBodies_[i], boneBodies_[j]);
            }
        }
    }

    // Create anatomical joints linking each bone to its parent
    for (size_t i = 0; i < n; ++i) {
        const auto& b = asset_.bones[i];
        if (b.parentIndex < 0 || static_cast<size_t>(b.parentIndex) >= n) {
            continue;
        }
        const size_t pIdx = static_cast<size_t>(b.parentIndex);

        JointDesc jd{};
        jd.type = b.jointType;
        jd.bodyA = boneBodies_[pIdx];
        jd.bodyB = boneBodies_[i];
        // The anchors seen from each body (the shape's frame): stored once, kept at unit length.
        jd.localFrameA = cyskalyr::normalized(cyskalyr::relativeTo(b.parentAnchor, asset_.bones[pIdx].shapeLocalOffset));
        jd.localFrameB = cyskalyr::normalized(cyskalyr::relativeTo(b.childAnchor, b.shapeLocalOffset));
        jd.collideConnected = false;
        jd.swingLimitY = b.swingLimitY;
        jd.swingLimitZ = b.swingLimitZ;
        jd.twistLowerLimit = b.twistLower;
        jd.twistUpperLimit = b.twistUpper;
        jd.enableLimits = true;
        jd.lowerLimit = b.twistLower;
        jd.upperLimit = b.twistUpper;
        jd.enableAngularDrive = (initialMode == SkeletalBodyMode::PhysicalAnimation) && (b.maxDriveTorque > 0.0f);
        // Hold the bind pose (identity when the anchors encode the bind-relative rotation, as the bridge does).
        jd.targetRelativeRotation = driveTargetFromPose(
            i, asset_.bones[pIdx].bindWorldTransform.rotation, b.bindWorldTransform.rotation);
        jd.driveStiffness = b.driveStiffness;
        jd.driveDamping = b.driveDamping;
        jd.maxDriveTorque = b.maxDriveTorque;
        jd.frictionTorque = b.jointFriction * (cyskalyr::max)(b.mass, 0.1f) * kStandardGravity;
        boneJoints_[i] = joints_.createJoint(jd);
    }

    return true;
}

void SkeletalPhysicsInstance::destroy() {
    for (const auto& [a, b] : exclusions_) {
        world_.removeCollisionExclusion(a, b);
    }
    exclusions_.clear();
    for (auto j : boneJoints_) {
        if (j.valid()) joints_.destroyJoint(j);
    }
    for (auto b : boneBodies_) {
        if (b.valid()) world_.destroyBody(b);
    }
    boneJoints_.clear();
    boneBodies_.clear();
    boneModes_.clear();
    lastBodyTransforms_.clear();
    lastLinearVelocities_.clear();
    lastAngularVelocities_.clear();
    bodyToBone_.clear();
    asset_.bones.clear();
}

void SkeletalPhysicsInstance::syncFromAnimationPose(
    const std::vector<cyskalyr::WorldRigidTransform>& boneWorldTransforms,
    float dt) {
    CYI_SCOPE("Cyphys/Skeleton/fromAnimation");
    const size_t n = (boneWorldTransforms.size() < boneBodies_.size())
        ? boneWorldTransforms.size() : boneBodies_.size();
    const bool validDt = isTimestep(dt);

    for (size_t i = 0; i < n; ++i) {
        const cyskalyr::WorldRigidTransform targetBodyTf = boneToBodyTransform(i, boneWorldTransforms[i]);
        const cyskalyr::Vec3 linVel = validDt
            ? cyskalyr::Vec3((targetBodyTf.translation - lastBodyTransforms_[i].translation) * (1.0 / static_cast<double>(dt)))
            : cyskalyr::Vec3::zero();
        const cyskalyr::Vec3 angVel = validDt
            ? computeAngularVelocityBetween(lastBodyTransforms_[i].rotation, targetBodyTf.rotation, dt)
            : cyskalyr::Vec3::zero();

        lastLinearVelocities_[i] = linVel;
        lastAngularVelocities_[i] = angVel;
        lastBodyTransforms_[i] = targetBodyTf;

        if (boneModes_[i] == SkeletalBodyMode::Kinematic) {
            if (!validDt) {
                world_.setBodyTransform(boneBodies_[i], targetBodyTf);
                world_.setBodyLinearVelocity(boneBodies_[i], cyskalyr::Vec3::zero());
                world_.setBodyAngularVelocity(boneBodies_[i], cyskalyr::Vec3::zero());
                continue;
            }
            // Velocity-only drive: PhysicsWorld::step advances kinematic bodies by v*dt (origin) and integrates
            // w*dt exactly (exponential map), so the body lands exactly on the target pose after the step.
            // Velocities are measured from the *current* body pose, which also absorbs any external teleport.
            const cyskalyr::WorldRigidTransform cur = world_.getBodyTransform(boneBodies_[i]);
            const cyskalyr::Vec3 driveV = cyskalyr::Vec3((targetBodyTf.translation - cur.translation) * (1.0 / static_cast<double>(dt)));
            const cyskalyr::Vec3 driveW = computeAngularVelocityBetween(cur.rotation, targetBodyTf.rotation, dt);
            world_.setBodyLinearVelocity(boneBodies_[i], driveV);
            world_.setBodyAngularVelocity(boneBodies_[i], driveW);
        } else if (boneModes_[i] == SkeletalBodyMode::PhysicalAnimation && boneJoints_[i].valid()) {
            const int32_t pIdx = asset_.bones[i].parentIndex;
            if (pIdx >= 0 && static_cast<size_t>(pIdx) < n) {
                const cyskalyr::Quat qParent = boneWorldTransforms[static_cast<size_t>(pIdx)].rotation;
                const cyskalyr::Quat qChild = boneWorldTransforms[i].rotation;
                joints_.setAngularDriveEnabled(boneJoints_[i], true);
                joints_.setAngularDriveTarget(boneJoints_[i], driveTargetFromPose(i, qParent, qChild));
            }
        }
    }
}

void SkeletalPhysicsInstance::teleportToAnimationPose(const std::vector<cyskalyr::WorldRigidTransform>& boneWorldTransforms) {
    const size_t n = (boneWorldTransforms.size() < boneBodies_.size())
        ? boneWorldTransforms.size() : boneBodies_.size();
    for (size_t i = 0; i < n; ++i) {
        const cyskalyr::WorldRigidTransform targetBodyTf = boneToBodyTransform(i, boneWorldTransforms[i]);
        lastBodyTransforms_[i] = targetBodyTf;
        lastLinearVelocities_[i] = cyskalyr::Vec3::zero();
        lastAngularVelocities_[i] = cyskalyr::Vec3::zero();
        if (boneModes_[i] == SkeletalBodyMode::Kinematic) {
            world_.setBodyTransform(boneBodies_[i], targetBodyTf);
            world_.setBodyLinearVelocity(boneBodies_[i], cyskalyr::Vec3::zero());
            world_.setBodyAngularVelocity(boneBodies_[i], cyskalyr::Vec3::zero());
        }
    }
}

cyskalyr::Quat SkeletalPhysicsInstance::driveTargetFromPose(size_t idx, const cyskalyr::Quat& parentBoneRot, const cyskalyr::Quat& childBoneRot) const noexcept {
    // The joint drive (Joints.cpp) steers qFrameB toward qFrameA * target, with
    //   qFrameA = qBodyA * localFrameA.rot = qParentBone * parentAnchor.rot
    //   qFrameB = qBodyB * localFrameB.rot = qChildBone  * childAnchor.rot
    // (the shapeLocalOffset rotations cancel). Hence target = parentAnchor.rot^-1 * qRel * childAnchor.rot
    // with qRel = qParentBone^-1 * qChildBone. Sending qRel directly would add the bind rotation stored in
    // parentAnchor.rot on top of the animated pose.
    const auto& b = asset_.bones[idx];
    const cyskalyr::Quat qRel = cyskalyr::conjugate(parentBoneRot) * childBoneRot;
    return cyskalyr::normalizeOr(cyskalyr::conjugate(b.parentAnchor.rotation) * qRel * b.childAnchor.rotation, cyskalyr::Quat::identity(), 1e-6f);
}

void SkeletalPhysicsInstance::applyBoneMode(size_t idx, SkeletalBodyMode mode) {
    if (idx >= boneBodies_.size()) return;
    const SkeletalBodyMode oldMode = boneModes_[idx];
    boneModes_[idx] = mode;

    if (mode == SkeletalBodyMode::Kinematic) {
        world_.setBodyMotionType(boneBodies_[idx], MotionType::Kinematic);
        if (boneJoints_[idx].valid()) {
            joints_.setAngularDriveEnabled(boneJoints_[idx], false);
        }
    } else {
        world_.setBodyMotionType(boneBodies_[idx], MotionType::Dynamic, (cyskalyr::max)(asset_.bones[idx].mass, 0.1f));
        // Transfer exact animation momentum seamlessly when switching from Kinematic -> Dynamic/PhysicalAnimation!
        if (oldMode == SkeletalBodyMode::Kinematic) {
            world_.setBodyLinearVelocity(boneBodies_[idx], lastLinearVelocities_[idx]);
            world_.setBodyAngularVelocity(boneBodies_[idx], lastAngularVelocities_[idx]);
        }
        if (boneJoints_[idx].valid()) {
            joints_.setAngularDriveEnabled(boneJoints_[idx], mode == SkeletalBodyMode::PhysicalAnimation);
        }
    }
}

void SkeletalPhysicsInstance::setMode(SkeletalBodyMode mode) {
    for (size_t i = 0; i < boneBodies_.size(); ++i) {
        applyBoneMode(i, mode);
    }
}

void SkeletalPhysicsInstance::setBranchMode(size_t rootBoneIndex, SkeletalBodyMode mode) {
    if (rootBoneIndex >= boneBodies_.size()) return;
    std::vector<uint8_t> inBranch(boneBodies_.size(), 0);
    inBranch[rootBoneIndex] = 1;
    // Propagate downward through hierarchy (handles arbitrary parent ordering in multiple passes if needed)
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t i = 0; i < asset_.bones.size(); ++i) {
            if (inBranch[i]) continue;
            const int32_t p = asset_.bones[i].parentIndex;
            if (p >= 0 && static_cast<size_t>(p) < inBranch.size() && inBranch[static_cast<size_t>(p)]) {
                inBranch[i] = 1;
                changed = true;
            }
        }
    }
    for (size_t i = 0; i < boneBodies_.size(); ++i) {
        if (inBranch[i]) {
            applyBoneMode(i, mode);
        }
    }
}

void SkeletalPhysicsInstance::readBackBoneTransforms(std::vector<cyskalyr::WorldRigidTransform>& outBoneWorldTransforms) const {
    CYI_SCOPE("Cyphys/Skeleton/readBack");
    outBoneWorldTransforms.resize(boneBodies_.size());
    for (size_t i = 0; i < boneBodies_.size(); ++i) {
        outBoneWorldTransforms[i] = boneWorldTransform(i);
    }
}

int32_t SkeletalPhysicsInstance::findBoneByBody(BodyId id) const noexcept {
    const auto it = bodyToBone_.find(id.packed());
    return (it != bodyToBone_.end()) ? it->second : -1;
}

BodyId SkeletalPhysicsInstance::boneBody(size_t boneIndex) const noexcept {
    return (boneIndex < boneBodies_.size()) ? boneBodies_[boneIndex] : BodyId::invalid();
}

ConstraintId SkeletalPhysicsInstance::boneJoint(size_t boneIndex) const noexcept {
    return (boneIndex < boneJoints_.size()) ? boneJoints_[boneIndex] : ConstraintId::invalid();
}

SkeletalBodyMode SkeletalPhysicsInstance::boneMode(size_t boneIndex) const noexcept {
    return (boneIndex < boneModes_.size()) ? boneModes_[boneIndex] : SkeletalBodyMode::Kinematic;
}

uint32_t SkeletalPhysicsInstance::boneHitboxTag(size_t boneIndex) const noexcept {
    return (boneIndex < asset_.bones.size()) ? asset_.bones[boneIndex].hitboxTag : 0u;
}

cyskalyr::WorldRigidTransform SkeletalPhysicsInstance::boneWorldTransform(size_t boneIndex) const noexcept {
    if (boneIndex >= boneBodies_.size()) return cyskalyr::WorldRigidTransform::identity();
    return bodyToBoneTransform(boneIndex, world_.getBodyTransform(boneBodies_[boneIndex]));
}

bool SkeletalPhysicsInstance::isFinite() const noexcept {
    for (auto b : boneBodies_) {
        const auto tf = world_.getBodyTransform(b);
        const auto v = world_.getBodyLinearVelocity(b);
        const auto w = world_.getBodyAngularVelocity(b);
        if (!cyskalyr::isFinite(tf.translation) || !cyskalyr::isFinite(tf.rotation) || !cyskalyr::isFinite(v) || !cyskalyr::isFinite(w)) {
            return false;
        }
    }
    return true;
}

namespace {

constexpr uint32_t kSkeletonState = 0x4C454B53u; // "SKEL"

} // namespace

void SkeletalPhysicsInstance::saveState(StateWriter& out) const {
    const size_t n = boneBodies_.size();
    out.begin(kSkeletonState);
    out.list(boneBodies_);
    out.array(boneJoints_.data(), n);
    out.array(boneModes_.data(), n);
    for (const cyskalyr::WorldRigidTransform& tf : lastBodyTransforms_) {
        out(tf);
    }
    out.array(lastLinearVelocities_.data(), n);
    out.array(lastAngularVelocities_.data(), n);
    saveBodyPairs(out, exclusions_);
}

Status SkeletalPhysicsInstance::restoreState(StateReader& in) {
    if (!in.begin(kSkeletonState)) return in.status();
    const auto bodies = in.list<BodyId>();
    const size_t n = bodies.count;
    const auto joints = in.array<ConstraintId>(n);
    const auto modes = in.array<SkeletalBodyMode>(n);
    // The bones are not in the state: they are those of the asset of this instance.
    if (n != 0 && n != asset_.bones.size()) in.fail();
    std::vector<cyskalyr::WorldRigidTransform> transforms(in.ok() ? n : 0u, cyskalyr::WorldRigidTransform::identity());
    for (cyskalyr::WorldRigidTransform& tf : transforms) {
        in(tf);
    }
    const auto linear = in.array<cyskalyr::Vec3>(n);
    const auto angular = in.array<cyskalyr::Vec3>(n);
    BodyPairs exclusions;
    readBodyPairs(in, exclusions);
    for (size_t i = 0; i < modes.count; ++i) {
        if (static_cast<uint32_t>(modes[i]) > static_cast<uint32_t>(SkeletalBodyMode::PhysicalAnimation)) in.fail();
    }
    if (!in.ok()) return in.status();

    const auto take = [](const auto& from, auto& to) {
        to.resize(from.count);
        from.copyTo(to.data());
    };
    take(bodies, boneBodies_);
    take(joints, boneJoints_);
    take(modes, boneModes_);
    lastBodyTransforms_ = std::move(transforms);
    take(linear, lastLinearVelocities_);
    take(angular, lastAngularVelocities_);
    exclusions_ = std::move(exclusions);
    bodyToBone_.clear();
    for (size_t i = 0; i < n; ++i) {
        if (boneBodies_[i].valid()) bodyToBone_[boneBodies_[i].packed()] = static_cast<int32_t>(i);
    }
    return in.status();
}

} // namespace cyphys
