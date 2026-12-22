#pragma once

#include "cyphys/collision/Channels.h"
#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/collision/Primitives.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>
#include "cyphys/world/PhysicsWorld.h"

#include <vector>

namespace cyphys {

enum class GroundState : uint8_t {
    InAir = 0,
    OnGround = 1,
    OnSteepSlope = 2,
};

struct CharacterSettings {
    float radius = 35.0f; // cm
    float halfHeight = 55.0f; // cm
    float maxSlopeAngleRad = 0.785398f; // 45 degrees
    float stepUpHeight = 35.0f; // cm
    float skinWidth = 2.0f; // cm
    /// While grounded, the character is snapped down onto walkable ground up to this distance (slopes, steps down).
    float groundSnapDistance = 30.0f; // cm
    /// Overlap-recovery (MTD) iterations run before the sweeps when a body ends up inside the capsule.
    uint32_t depenetrationIterations = 4;
    float mass = 75.0f;
    /// How hard the character pushes the dynamic bodies it walks into: heavy ones gather speed accordingly, and none
    /// is pushed faster than the character walks (0: it pushes nothing).
    float pushStrength = 1.0f;
    CollisionFilter filter{CollisionChannel::Pawn, kAllChannelsMask, kNoChannelsMask};
};

/// Virtual capsule character controller supporting slopes (up and down), stairs (step-up, edge support
/// validated by a downward ray), ground snapping, overlap recovery, moving platforms, and dynamic pushing.
/// At most ~9 scene queries per update (4 slide sweeps, one step-up attempt of 3 casts, 1 vertical, 1 ground).
class CharacterController {
public:
    CharacterController(PhysicsWorld& world, const cyskalyr::DVec3& initialPosition, const CharacterSettings& settings = {});

    /// Moves the character using desired velocity (cm/s: x, y horizontal; z > 0 jumps) over dt seconds.
    void update(const cyskalyr::Vec3& desiredVelocity, float dt);

    [[nodiscard]] const cyskalyr::DVec3& position() const noexcept { return position_; }
    void setPosition(const cyskalyr::DVec3& p) noexcept { position_ = p; }
    [[nodiscard]] const cyskalyr::Vec3& linearVelocity() const noexcept { return velocity_; }
    void setLinearVelocity(const cyskalyr::Vec3& v) noexcept { velocity_ = v; }

    [[nodiscard]] GroundState groundState() const noexcept { return groundState_; }
    [[nodiscard]] bool isGrounded() const noexcept { return groundState_ == GroundState::OnGround; }
    [[nodiscard]] const cyskalyr::Vec3& groundNormal() const noexcept { return groundNormal_; }
    [[nodiscard]] BodyId groundBodyId() const noexcept { return groundBodyId_; }
    /// The material slot of the triangle underfoot (mesh or height field), for footsteps; 0 on the other shapes.
    [[nodiscard]] uint16_t groundMaterialSlot() const noexcept { return groundMaterialSlot_; }

    /// See SavedState. A restore that fails changes nothing.
    void saveState(StateWriter& out) const;
    [[nodiscard]] Status restoreState(StateReader& in);

private:
    void probeGround(bool allowSnap);
    bool tryStepUp(const cyskalyr::Vec3& horizMove, float& outStepHeight);
    void applyDynamicPush(BodyId hitBody, const cyskalyr::Vec3& normal, const cyskalyr::Vec3& vel, float dt);
    /// Pushes the capsule out of overlapping blocking bodies (minimum translation, a few iterations).
    bool depenetrate();
    /// Decides whether a downward shape-cast hit supports the character. Steep normals from an edge or a
    /// stair corner are validated with a short downward ray just past the contact point.
    [[nodiscard]] bool isWalkableSupport(const ShapeCastHit& hit, const cyskalyr::DVec3& castStart, float castDistance,
                                         cyskalyr::Vec3& outNormal) const;
    [[nodiscard]] QueryFilter makeQueryFilter() const noexcept;

    PhysicsWorld& world_;
    CharacterSettings settings_;
    CapsuleShape capsule_;
    cyskalyr::DVec3 position_ = cyskalyr::DVec3::zero();
    cyskalyr::Vec3 velocity_ = cyskalyr::Vec3::zero();
    GroundState groundState_ = GroundState::InAir;
    cyskalyr::Vec3 groundNormal_ = cyskalyr::Vec3::unitZ();
    BodyId groundBodyId_ = BodyId::invalid();
    uint16_t groundMaterialSlot_ = 0;

    // Scratch reused every update (no steady-state allocation).
    std::vector<BodyId> overlapCandidates_;
    std::vector<ContactManifold> manifoldScratch_;
};

} // namespace cyphys
