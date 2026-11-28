#pragma once

#include "cyphys/collision/Channels.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/math/Lwc.h"
#include "cyphys/world/PhysicsWorld.h"

namespace cyphys {

enum class GroundState : uint8_t {
    InAir = 0,
    OnGround = 1,
    OnSteepSlope = 2,
};

struct CharacterSettings {
    float radius = 0.35f;
    float halfHeight = 0.55f;
    float maxSlopeAngleRad = 0.785398f; // 45 degrees
    float stepUpHeight = 0.35f;
    float skinWidth = 0.02f;
    float mass = 75.0f;
    float pushStrength = 1.0f;
    CollisionFilter filter{CollisionChannel::Pawn, kAllChannelsMask, kNoChannelsMask};
};

/// Virtual capsule character controller supporting slopes, stairs (step-up), moving platforms, and dynamic pushing.
class CharacterController {
public:
    CharacterController(PhysicsWorld& world, const WorldPos& initialPosition, const CharacterSettings& settings = {});

    /// Moves the character using desired velocity (m/s) over dt seconds.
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
    void probeGround();
    bool tryStepUp(const Vec3& horizMove, float& outStepHeight);
    void applyDynamicPush(BodyId hitBody, const Vec3& normal, const Vec3& vel, float dt);

    PhysicsWorld& world_;
    CharacterSettings settings_;
    CapsuleShape capsule_;
    WorldPos position_ = WorldPos::zero();
    Vec3 velocity_ = Vec3::zero();
    GroundState groundState_ = GroundState::InAir;
    Vec3 groundNormal_ = Vec3::unitY();
    BodyId groundBodyId_ = BodyId::invalid();
};

} // namespace cyphys
