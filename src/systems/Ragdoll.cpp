#include "cyphys/systems/Ragdoll.h"

namespace cyphys {

Ragdoll::Ragdoll(PhysicsWorld& world, JointManager& joints)
    : world_(world), joints_(joints) {}

bool Ragdoll::build(const std::vector<RagdollBoneDesc>& bones) {
    destroy();
    if (bones.empty()) {
        return false;
    }

    descs_ = bones;
    boneBodies_.resize(bones.size(), BodyId::invalid());
    boneJoints_.resize(bones.size(), ConstraintId::invalid());

    // Create bone rigid bodies (disable self-collision within ragdoll via Custom0 channel)
    for (size_t i = 0; i < bones.size(); ++i) {
        BodyDesc bd{};
        bd.motionType = MotionType::Dynamic;
        bd.transform = bones[i].initialTransform;
        bd.shape = bones[i].shape;
        bd.massOverride = bones[i].mass;
        bd.linearDamping = 0.08f;
        bd.angularDamping = 0.12f;
        bd.allowSleep = true;
        bd.filter.channel = CollisionChannel::Custom0;
        bd.filter.blockMask = kAllChannelsMask & ~channelBit(CollisionChannel::Custom0);
        boneBodies_[i] = world_.createBody(bd);
    }

    // Link each non-root bone to its parent with ConeTwist or Hinge joint
    for (size_t i = 0; i < bones.size(); ++i) {
        const int32_t parentIdx = bones[i].parentIndex;
        if (parentIdx < 0 || static_cast<size_t>(parentIdx) >= bones.size()) {
            continue;
        }
        JointDesc jd{};
        jd.type = bones[i].jointType;
        jd.bodyA = boneBodies_[static_cast<size_t>(parentIdx)];
        jd.bodyB = boneBodies_[i];
        jd.localFrameA = bones[i].parentAnchor;
        jd.localFrameB = bones[i].childAnchor;
        jd.swingLimitY = bones[i].swingLimitY;
        jd.swingLimitZ = bones[i].swingLimitZ;
        jd.twistLowerLimit = bones[i].twistLower;
        jd.twistUpperLimit = bones[i].twistUpper;
        jd.enableLimits = true;
        jd.lowerLimit = bones[i].twistLower;
        jd.upperLimit = bones[i].twistUpper;
        jd.enableAngularDrive = (bones[i].maxDriveTorque > 0.0f);
        jd.targetRelativeRotation = Quat::identity();
        jd.driveStiffness = bones[i].driveStiffness;
        jd.driveDamping = bones[i].driveDamping;
        jd.maxDriveTorque = bones[i].maxDriveTorque;
        boneJoints_[i] = joints_.createJoint(jd);
    }

    return true;
}

void Ragdoll::destroy() {
    for (auto j : boneJoints_) {
        if (j.valid()) joints_.destroyJoint(j);
    }
    for (auto b : boneBodies_) {
        if (b.valid()) world_.destroyBody(b);
    }
    boneJoints_.clear();
    boneBodies_.clear();
    descs_.clear();
}

void Ragdoll::driveToPose(const std::vector<Quat>& targetLocalRotations) {
    const size_t n = (targetLocalRotations.size() < boneJoints_.size())
        ? targetLocalRotations.size() : boneJoints_.size();
    for (size_t i = 0; i < n; ++i) {
        if (boneJoints_[i].valid()) {
            joints_.setAngularDriveEnabled(boneJoints_[i], true);
            joints_.setAngularDriveTarget(boneJoints_[i], targetLocalRotations[i]);
        }
    }
}

void Ragdoll::setMotorsEnabled(bool enabled) {
    for (auto j : boneJoints_) {
        if (j.valid()) {
            joints_.setAngularDriveEnabled(j, enabled);
        }
    }
}

BodyId Ragdoll::boneBody(size_t idx) const noexcept {
    return (idx < boneBodies_.size()) ? boneBodies_[idx] : BodyId::invalid();
}

ConstraintId Ragdoll::boneJoint(size_t idx) const noexcept {
    return (idx < boneJoints_.size()) ? boneJoints_[idx] : ConstraintId::invalid();
}

WorldTransform Ragdoll::boneTransform(size_t idx) const noexcept {
    if (idx >= boneBodies_.size()) return WorldTransform::identity();
    return world_.getBodyTransform(boneBodies_[idx]);
}

bool Ragdoll::isFinite() const noexcept {
    for (auto b : boneBodies_) {
        const auto tf = world_.getBodyTransform(b);
        const auto v = world_.getBodyLinearVelocity(b);
        const auto w = world_.getBodyAngularVelocity(b);
        if (!tf.position.isFinite() || !tf.rotation.isFinite() || !v.isFinite() || !w.isFinite()) {
            return false;
        }
    }
    return true;
}

} // namespace cyphys
