#include <CyInsightLib/Macros.hpp>
#include "cyphys/systems/Ragdoll.h"
#include "world/StateLists.h"

namespace cyphys {

Ragdoll::Ragdoll(PhysicsWorld& world, JointManager& joints)
    : world_(&world), joints_(&joints) {}

Ragdoll::~Ragdoll() {
    destroy();
}

Ragdoll::Ragdoll(Ragdoll&& other) noexcept
    : world_(other.world_),
      joints_(other.joints_),
      boneBodies_(std::move(other.boneBodies_)),
      boneJoints_(std::move(other.boneJoints_)),
      descs_(std::move(other.descs_)),
      exclusions_(std::move(other.exclusions_)) {
    other.boneBodies_.clear();
    other.boneJoints_.clear();
    other.descs_.clear();
    other.exclusions_.clear();
}

Ragdoll& Ragdoll::operator=(Ragdoll&& other) noexcept {
    if (this != &other) {
        destroy();
        world_ = other.world_;
        joints_ = other.joints_;
        boneBodies_ = std::move(other.boneBodies_);
        boneJoints_ = std::move(other.boneJoints_);
        descs_ = std::move(other.descs_);
        exclusions_ = std::move(other.exclusions_);
        other.boneBodies_.clear();
        other.boneJoints_.clear();
        other.descs_.clear();
        other.exclusions_.clear();
    }
    return *this;
}

bool Ragdoll::build(const std::vector<RagdollBoneDesc>& bones, bool disableSelfCollision) {
    destroy();
    if (bones.empty()) {
        return false;
    }

    descs_ = bones;
    boneBodies_.resize(bones.size(), BodyId::invalid());
    boneJoints_.resize(bones.size(), ConstraintId::invalid());
    std::vector<cyskalyr::DAabb> buildBounds(bones.size(), cyskalyr::DAabb::empty());

    // Bone rigid bodies. Custom0 blocks itself so that two ragdolls collide; intra-ragdoll pairs are
    // filtered individually below.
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
        bd.filter.blockMask = kAllChannelsMask;
        boneBodies_[i] = world_->createBody(bd);
        if (bd.shape) {
            buildBounds[i] = cyskalyr::transformed(bd.transform, bd.shape->localBounds());
        }
    }

    // Parent/child pairs and pairs already interpenetrating at build time never collide.
    for (size_t i = 0; i < bones.size(); ++i) {
        for (size_t j = i + 1; j < bones.size(); ++j) {
            const bool adjacent = bones[i].parentIndex == static_cast<int32_t>(j)
                || bones[j].parentIndex == static_cast<int32_t>(i);
            if (disableSelfCollision || adjacent || cyskalyr::overlaps(buildBounds[i], buildBounds[j])) {
                world_->addCollisionExclusion(boneBodies_[i], boneBodies_[j]);
                exclusions_.emplace_back(boneBodies_[i], boneBodies_[j]);
            }
        }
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
        jd.collideConnected = false;
        jd.swingLimitY = bones[i].swingLimitY;
        jd.swingLimitZ = bones[i].swingLimitZ;
        jd.twistLowerLimit = bones[i].twistLower;
        jd.twistUpperLimit = bones[i].twistUpper;
        jd.enableLimits = true;
        jd.lowerLimit = bones[i].twistLower;
        jd.upperLimit = bones[i].twistUpper;
        jd.enableAngularDrive = (bones[i].maxDriveTorque > 0.0f);
        // Hold the build pose.
        const cyskalyr::Quat qRel = cyskalyr::conjugate(bones[static_cast<size_t>(parentIdx)].initialTransform.rotation)
            * bones[i].initialTransform.rotation;
        jd.targetRelativeRotation = cyskalyr::normalizeOr(cyskalyr::conjugate(bones[i].parentAnchor.rotation) * qRel
            * bones[i].childAnchor.rotation, cyskalyr::Quat::identity(), 1e-6f);
        jd.driveStiffness = bones[i].driveStiffness;
        jd.driveDamping = bones[i].driveDamping;
        jd.maxDriveTorque = bones[i].maxDriveTorque;
        jd.frictionTorque = bones[i].jointFriction * bones[i].mass * kStandardGravity;
        boneJoints_[i] = joints_->createJoint(jd);
    }

    return true;
}

void Ragdoll::destroy() {
    if (world_) {
        for (const auto& [a, b] : exclusions_) {
            world_->removeCollisionExclusion(a, b);
        }
    }
    if (joints_) {
        for (auto j : boneJoints_) {
            if (j.valid()) joints_->destroyJoint(j);
        }
    }
    if (world_) {
        for (auto b : boneBodies_) {
            if (b.valid()) world_->destroyBody(b);
        }
    }
    exclusions_.clear();
    boneJoints_.clear();
    boneBodies_.clear();
    descs_.clear();
}

void Ragdoll::driveToPose(const std::vector<cyskalyr::Quat>& targetLocalRotations) {
    CYI_SCOPE("Cyphys/Ragdoll/driveToPose");
    const size_t n = (targetLocalRotations.size() < boneJoints_.size())
        ? targetLocalRotations.size() : boneJoints_.size();
    for (size_t i = 0; i < n; ++i) {
        if (boneJoints_[i].valid()) {
            // Joints.cpp drives qFrameB toward qFrameA * target with qFrame = qBody * anchor.rot, so the
            // body-relative target must be expressed in the anchor frames.
            const cyskalyr::Quat target = cyskalyr::normalizeOr(cyskalyr::conjugate(descs_[i].parentAnchor.rotation) * targetLocalRotations[i]
                * descs_[i].childAnchor.rotation, cyskalyr::Quat::identity(), 1e-6f);
            joints_->setAngularDriveEnabled(boneJoints_[i], true);
            joints_->setAngularDriveTarget(boneJoints_[i], target);
        }
    }
}

void Ragdoll::setMotorsEnabled(bool enabled) {
    for (auto j : boneJoints_) {
        if (j.valid()) {
            joints_->setAngularDriveEnabled(j, enabled);
        }
    }
}

BodyId Ragdoll::boneBody(size_t idx) const noexcept {
    return (idx < boneBodies_.size()) ? boneBodies_[idx] : BodyId::invalid();
}

ConstraintId Ragdoll::boneJoint(size_t idx) const noexcept {
    return (idx < boneJoints_.size()) ? boneJoints_[idx] : ConstraintId::invalid();
}

cyskalyr::WorldRigidTransform Ragdoll::boneTransform(size_t idx) const noexcept {
    if (idx >= boneBodies_.size()) return cyskalyr::WorldRigidTransform::identity();
    return world_->getBodyTransform(boneBodies_[idx]);
}

bool Ragdoll::isFinite() const noexcept {
    for (auto b : boneBodies_) {
        const auto tf = world_->getBodyTransform(b);
        const auto v = world_->getBodyLinearVelocity(b);
        const auto w = world_->getBodyAngularVelocity(b);
        if (!cyskalyr::isFinite(tf.translation) || !cyskalyr::isFinite(tf.rotation) || !cyskalyr::isFinite(v) || !cyskalyr::isFinite(w)) {
            return false;
        }
    }
    return true;
}

namespace {

constexpr uint32_t kRagdollState = 0x4C444752u; // "RGDL"

} // namespace

void Ragdoll::saveState(StateWriter& out) const {
    out.begin(kRagdollState);
    out.list(boneBodies_);
    out.array(boneJoints_.data(), boneBodies_.size());
    saveBodyPairs(out, exclusions_);
}

Status Ragdoll::restoreState(StateReader& in) {
    std::vector<BodyId> bodies;
    std::vector<ConstraintId> joints;
    BodyPairs exclusions;
    if (in.begin(kRagdollState)) {
        in.list(bodies);
        const auto saved = in.array<ConstraintId>(bodies.size());
        joints.resize(saved.count);
        saved.copyTo(joints.data());
        readBodyPairs(in, exclusions);
        // The bones are not in the state: the anchors and the shapes are those this ragdoll was built with.
        if (!bodies.empty() && bodies.size() != descs_.size()) in.fail();
    }
    if (in.ok()) {
        boneBodies_ = std::move(bodies);
        boneJoints_ = std::move(joints);
        exclusions_ = std::move(exclusions);
    }
    return in.status();
}

} // namespace cyphys
