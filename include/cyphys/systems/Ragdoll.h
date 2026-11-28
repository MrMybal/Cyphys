#pragma once

#include "cyphys/collision/Shape.h"
#include "cyphys/constraints/Joints.h"
#include "cyphys/math/Lwc.h"
#include "cyphys/world/PhysicsWorld.h"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace cyphys {

struct RagdollBoneDesc {
    std::string name;
    int32_t parentIndex = -1; // -1 for root bone
    std::shared_ptr<const Shape> shape;
    WorldTransform initialTransform = WorldTransform::identity();
    Transform parentAnchor = Transform::identity();
    Transform childAnchor = Transform::identity();
    float mass = 5.0f;
    JointType jointType = JointType::ConeTwist;
    float swingLimitY = 0.7f;
    float swingLimitZ = 0.7f;
    float twistLower = -0.4f;
    float twistUpper = 0.4f;
    float driveStiffness = 120.0f;
    float driveDamping = 12.0f;
    float maxDriveTorque = 300.0f;
};

/// Articulated physical skeleton built from rigid bodies + ConeTwist/Hinge joints with animation pose motor drive.
class Ragdoll {
public:
    Ragdoll(PhysicsWorld& world, JointManager& joints);

    bool build(const std::vector<RagdollBoneDesc>& bones);
    void destroy();

    /// Drives all articulated joints toward desired parent-relative bone orientations (active ragdoll).
    void driveToPose(const std::vector<Quat>& targetLocalRotations);

    /// Switches off joint motor drives for limp ragdoll collapse.
    void setMotorsEnabled(bool enabled);

    [[nodiscard]] size_t boneCount() const noexcept { return boneBodies_.size(); }
    [[nodiscard]] BodyId boneBody(size_t idx) const noexcept;
    [[nodiscard]] ConstraintId boneJoint(size_t idx) const noexcept;
    [[nodiscard]] WorldTransform boneTransform(size_t idx) const noexcept;
    [[nodiscard]] bool isFinite() const noexcept;

private:
    PhysicsWorld& world_;
    JointManager& joints_;
    std::vector<BodyId> boneBodies_;
    std::vector<ConstraintId> boneJoints_;
    std::vector<RagdollBoneDesc> descs_;
};

} // namespace cyphys
