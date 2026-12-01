#pragma once

#include "cyphys/collision/Channels.h"
#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/math/Lwc.h"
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
    float pushStrength = 1.0f;
    CollisionFilter filter{CollisionChannel::Pawn, kAllChannelsMask, kNoChannelsMask};
};

/// Virtual capsule character controller supporting slopes (up and down), stairs (step-up, edge support
/// validated by a downward ray), ground snapping, overlap recovery, moving platforms, and dynamic pushing.
/// At most ~9 scene queries per update (4 slide sweeps, one step-up attempt of 3 casts, 1 vertical, 1 ground).
class CharacterController {
public:
    CharacterController(PhysicsWorld& world, const WorldPos& initialPosition, const CharacterSettings& settings = {});

    /// Moves the character using desired velocity (cm/s: x, y horizontal; z > 0 jumps) over dt seconds.
    void update(const Vec3& desiredVelocity, float dt);

    [[nodiscard]] const WorldPos& position() const noexcept { return position_; }
    void setPosition(const WorldPos& p) noexcept { position_ = p; }
    [[nodiscard]] const Vec3& linearVelocity() const noexcept { return velocity_; }
    void setLinearVelocity(const Vec3& v) noexcept { velocity_ = v; }

    [[nodiscard]] GroundState groundState() const noexcept { return groundState_; }
    [[nodiscard]] bool isGrounded() const noexcept { return groundState_ == GroundState::OnGround; }
    [[nodiscard]] const Vec3& groundNormal() const noexcept { return groundNormal_; }
    [[nodiscard]] BodyId groundBodyId() const noexcept { return groundBodyId_; }

private:
    void probeGround(bool allowSnap);
    bool tryStepUp(const Vec3& horizMove, float& outStepHeight);
    void applyDynamicPush(BodyId hitBody, const Vec3& normal, const Vec3& vel, float dt);
    /// Pushes the capsule out of overlapping blocking bodies (minimum translation, a few iterations).
    bool depenetrate();
    /// Decides whether a downward shape-cast hit supports the character. Steep normals from an edge or a
    /// stair corner are validated with a short downward ray just past the contact point.
    [[nodiscard]] bool isWalkableSupport(const ShapeCastHit& hit, const WorldPos& castStart, float castDistance,
                                         Vec3& outNormal) const;
    [[nodiscard]] QueryFilter makeQueryFilter() const noexcept;

    PhysicsWorld& world_;
    CharacterSettings settings_;
    CapsuleShape capsule_;
    WorldPos position_ = WorldPos::zero();
    Vec3 velocity_ = Vec3::zero();
    GroundState groundState_ = GroundState::InAir;
    Vec3 groundNormal_ = Vec3::unitZ();
    BodyId groundBodyId_ = BodyId::invalid();

    // Scratch reused every update (no steady-state allocation).
    std::vector<BodyId> overlapCandidates_;
    std::vector<ContactManifold> manifoldScratch_;
};

} // namespace cyphys
