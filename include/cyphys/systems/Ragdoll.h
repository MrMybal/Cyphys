#pragma once

#include "cyphys/collision/Shape.h"
#include "cyphys/constraints/Joints.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>
#include "cyphys/world/PhysicsWorld.h"

#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace cyphys {

struct RagdollBoneDesc {
    std::string name;
    int32_t parentIndex = -1; // -1 for root bone
    std::shared_ptr<const Shape> shape;
    cyskalyr::WorldRigidTransform initialTransform = cyskalyr::WorldRigidTransform::identity();
    cyskalyr::RigidTransform parentAnchor = cyskalyr::RigidTransform::identity();
    cyskalyr::RigidTransform childAnchor = cyskalyr::RigidTransform::identity();
    float mass = 5.0f;
    JointType jointType = JointType::ConeTwist;
    float swingLimitY = 0.7f;
    float swingLimitZ = 0.7f;
    float twistLower = -0.4f;
    float twistUpper = 0.4f;
    float driveStiffness = 1.2e6f; // kg.cm^2/s^2 per rad (120 N.m/rad)
    float driveDamping = 1.2e5f; // kg.cm^2/s per rad (12 N.m.s/rad)
    float maxDriveTorque = 3.0e6f; // kg.cm^2/s^2 (300 N.m)
    /// Friction of the joint once nothing drives it: it holds the weight of the bone this far from it, cm. It lets a limp
    /// body come to rest; 0 for none.
    float jointFriction = 1.0f;
};

/// Articulated physical skeleton built from rigid bodies + ConeTwist/Hinge joints with animation pose motor drive.
/// Owns its bodies, joints and collision exclusions: destroyed with the object (RAII), movable, not copyable.
/// The PhysicsWorld and JointManager must outlive the ragdoll.
class Ragdoll {
public:
    Ragdoll(PhysicsWorld& world, JointManager& joints);
    ~Ragdoll();

    Ragdoll(const Ragdoll&) = delete;
    Ragdoll& operator=(const Ragdoll&) = delete;
    Ragdoll(Ragdoll&& other) noexcept;
    Ragdoll& operator=(Ragdoll&& other) noexcept;

    /// Builds the bone bodies (channel Custom0, which blocks itself so that different ragdolls collide) and
    /// joints. Parent/child bones and bones overlapping at build time never collide with each other;
    /// `disableSelfCollision` excludes every intra-ragdoll pair.
    bool build(const std::vector<RagdollBoneDesc>& bones, bool disableSelfCollision = false);
    void destroy();

    /// Drives all articulated joints toward desired parent-relative bone orientations (active ragdoll):
    /// targetLocalRotations[i] = qParentBody^-1 * qChildBody. Anchor rotations are compensated internally.
    void driveToPose(const std::vector<cyskalyr::Quat>& targetLocalRotations);

    /// Switches off joint motor drives for limp ragdoll collapse.
    void setMotorsEnabled(bool enabled);

    [[nodiscard]] size_t boneCount() const noexcept { return boneBodies_.size(); }
    [[nodiscard]] BodyId boneBody(size_t idx) const noexcept;
    [[nodiscard]] ConstraintId boneJoint(size_t idx) const noexcept;
    [[nodiscard]] cyskalyr::WorldRigidTransform boneTransform(size_t idx) const noexcept;
    [[nodiscard]] bool isFinite() const noexcept;

    /// See SavedState: which bodies and joints are the bones, their motion being in the states of the world and of the
    /// joints. To restore in a ragdoll built with the same bones, before the world is restored. A restore that fails
    /// changes nothing.
    void saveState(StateWriter& out) const;
    [[nodiscard]] Status restoreState(StateReader& in);

private:
    PhysicsWorld* world_ = nullptr;
    JointManager* joints_ = nullptr;
    std::vector<BodyId> boneBodies_;
    std::vector<ConstraintId> boneJoints_;
    std::vector<RagdollBoneDesc> descs_;
    std::vector<std::pair<BodyId, BodyId>> exclusions_;
};

} // namespace cyphys
