#pragma once

#include "cyphys/collision/Channels.h"
#include "cyphys/collision/Shape.h"
#include "cyphys/constraints/Joints.h"
#include "cyphys/math/Poses.h"
#include "cyphys/world/PhysicsWorld.h"

#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace cyphys {

enum class SkeletalBodyMode : uint8_t {
    /// Driven strictly by animation bone transforms (exact hitboxes, pushes dynamic objects & cloth).
    Kinematic = 0,
    /// Full physics simulation (limp ragdoll).
    Dynamic = 1,
    /// Dynamic physics with active angular motor drives tracking the animation pose.
    PhysicalAnimation = 2,
};

struct SkeletalBoneSetup {
    std::string name;
    int32_t parentIndex = -1;
    std::shared_ptr<const Shape> shape;
    /// Transform from bone pivot to collision shape center (e.g., capsule centered along limb segment).
    Transform shapeLocalOffset = Transform::identity();
    WorldTransform bindWorldTransform = WorldTransform::identity();
    float mass = 4.0f;
    JointType jointType = JointType::ConeTwist;
    Transform parentAnchor = Transform::identity();
    Transform childAnchor = Transform::identity();
    float swingLimitY = 0.7f;
    float swingLimitZ = 0.7f;
    float twistLower = -0.45f;
    float twistUpper = 0.45f;
    float driveStiffness = 1.4e6f; // kg.cm^2/s^2 per rad (140 N.m/rad)
    float driveDamping = 1.4e5f; // kg.cm^2/s per rad (14 N.m.s/rad)
    float maxDriveTorque = 3.5e6f; // kg.cm^2/s^2 (350 N.m)
    /// Optional gameplay tag (e.g. head=1, torso=2, limb=3) packed into BodyDesc::userData.
    uint32_t hitboxTag = 0;
};

/// Reusable skeletal physics descriptor (analogous to Unreal Engine's UPhysicsAsset).
struct SkeletalPhysicsAsset {
    std::vector<SkeletalBoneSetup> bones;
    /// Self-collision policy. Parent/child bones never collide, nor do bones whose shapes already overlap
    /// at bind pose. When true, no two bones of the same instance collide at all. Bones of *different*
    /// instances always collide with each other (both use the same channel, which blocks itself).
    bool disableSelfCollision = false;

    [[nodiscard]] int32_t findBoneIndex(std::string_view boneName) const noexcept {
        for (size_t i = 0; i < bones.size(); ++i) {
            if (bones[i].name == boneName) return static_cast<int32_t>(i);
        }
        return -1;
    }

    [[nodiscard]] bool empty() const noexcept { return bones.empty(); }
};

/// Live skeletal physics instance supporting Kinematic hitboxes, Physical Animation, and full/partial Ragdoll.
class SkeletalPhysicsInstance {
public:
    SkeletalPhysicsInstance(PhysicsWorld& world, JointManager& joints);
    ~SkeletalPhysicsInstance();

    SkeletalPhysicsInstance(const SkeletalPhysicsInstance&) = delete;
    SkeletalPhysicsInstance& operator=(const SkeletalPhysicsInstance&) = delete;

    /// `selfChannel` is the collision channel of every bone body. It is no longer masked against itself:
    /// intra-skeleton collisions are filtered per body pair (see SkeletalPhysicsAsset::disableSelfCollision),
    /// so two characters on the same channel collide with each other.
    bool instantiate(
        const SkeletalPhysicsAsset& asset,
        const WorldTransform& rootWorldTransform = WorldTransform::identity(),
        SkeletalBodyMode initialMode = SkeletalBodyMode::Kinematic,
        CollisionChannel selfChannel = CollisionChannel::Custom0);

    void destroy();

    /// Synchronizes animated bone world transforms for the next `world.step(dt)`.
    /// Kinematic bones are driven by velocity only (linear + angular) so that after the step they sit exactly
    /// on the animated pose (and push dynamic objects with the true animation velocity). PhysicalAnimation
    /// bones get their joint drive target set to the animated parent-relative rotation.
    void syncFromAnimationPose(const std::vector<WorldTransform>& boneWorldTransforms, float dt);

    /// Teleports every Kinematic bone onto the given pose with zero velocity (no sweep through the world).
    void teleportToAnimationPose(const std::vector<WorldTransform>& boneWorldTransforms);

    /// Switches all bones to the requested mode, seamlessly transferring animation velocities into ragdoll!
    void setMode(SkeletalBodyMode mode);

    /// Switches a single bone and all of its descendants to `mode` (supports partial ragdoll!).
    void setBranchMode(size_t rootBoneIndex, SkeletalBodyMode mode);

    /// Reads back current bone pivot transforms in world space (for animation blending / rendering).
    void readBackBoneTransforms(std::vector<WorldTransform>& outBoneWorldTransforms) const;

    /// Fast lookup from a hit `BodyId` (e.g. RaycastHit / ContactEvent) to bone index (-1 if not part of skeleton).
    [[nodiscard]] int32_t findBoneByBody(BodyId id) const noexcept;

    [[nodiscard]] size_t boneCount() const noexcept { return boneBodies_.size(); }
    [[nodiscard]] BodyId boneBody(size_t boneIndex) const noexcept;
    [[nodiscard]] ConstraintId boneJoint(size_t boneIndex) const noexcept;
    [[nodiscard]] SkeletalBodyMode boneMode(size_t boneIndex) const noexcept;
    [[nodiscard]] uint32_t boneHitboxTag(size_t boneIndex) const noexcept;
    [[nodiscard]] WorldTransform boneWorldTransform(size_t boneIndex) const noexcept;
    [[nodiscard]] bool isFinite() const noexcept;

private:
    void applyBoneMode(size_t idx, SkeletalBodyMode mode);
    [[nodiscard]] cyskalyr::Quat driveTargetFromPose(size_t idx, const cyskalyr::Quat& parentBoneRot, const cyskalyr::Quat& childBoneRot) const noexcept;
    [[nodiscard]] WorldTransform boneToBodyTransform(size_t idx, const WorldTransform& boneWorldTf) const noexcept;
    [[nodiscard]] WorldTransform bodyToBoneTransform(size_t idx, const WorldTransform& bodyWorldTf) const noexcept;

    PhysicsWorld& world_;
    JointManager& joints_;
    SkeletalPhysicsAsset asset_;
    std::vector<BodyId> boneBodies_;
    std::vector<ConstraintId> boneJoints_;
    std::vector<SkeletalBodyMode> boneModes_;
    std::vector<WorldTransform> lastBodyTransforms_;
    std::vector<cyskalyr::Vec3> lastLinearVelocities_;
    std::vector<cyskalyr::Vec3> lastAngularVelocities_;
    std::unordered_map<uint64_t, int32_t> bodyToBone_;
    /// Body pairs registered with PhysicsWorld::addCollisionExclusion (removed again in destroy()).
    std::vector<std::pair<BodyId, BodyId>> exclusions_;
};

} // namespace cyphys
