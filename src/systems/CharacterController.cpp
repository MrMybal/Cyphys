#include "cyphys/systems/CharacterController.h"

#include <cmath>

namespace cyphys {

CharacterController::CharacterController(
    PhysicsWorld& world,
    const WorldPos& initialPosition,
    const CharacterSettings& settings)
    : world_(world),
      settings_(settings),
      capsule_(settings.radius, settings.halfHeight),
      position_(initialPosition) {
    probeGround();
}

void CharacterController::probeGround() {
    QueryFilter qf{};
    qf.complexity = QueryComplexity::Any;
    qf.filter = settings_.filter;

    const float probeDist = settings_.skinWidth + 0.08f;
    ShapeCastHit hit{};
    if (world_.queries().shapeCast(
            capsule_,
            WorldTransform{position_, Quat::identity()},
            Vec3{0.0f, -1.0f, 0.0f},
            probeDist,
            qf,
            hit)) {
        groundNormal_ = hit.normal.normalized(Vec3::unitY());
        groundBodyId_ = hit.bodyId;
        const float cosSlope = groundNormal_.dot(Vec3::unitY());
        const float minCos = math::detCos(settings_.maxSlopeAngleRad);
        groundState_ = (cosSlope >= minCos) ? GroundState::OnGround : GroundState::OnSteepSlope;
        if (hit.fraction > 0.0f && groundState_ == GroundState::OnGround) {
            const float drop = math::max(0.0f, hit.fraction * probeDist - settings_.skinWidth);
            position_.y -= static_cast<double>(drop);
        }
    } else {
        groundState_ = GroundState::InAir;
        groundNormal_ = Vec3::unitY();
        groundBodyId_ = BodyId::invalid();
    }
}

bool CharacterController::tryStepUp(const Vec3& horizMove, float& outStepHeight) {
    const float hLen = horizMove.length();
    if (hLen <= math::kEpsilon || settings_.stepUpHeight <= 0.0f) {
        return false;
    }

    QueryFilter qf{};
    qf.complexity = QueryComplexity::Any;
    qf.filter = settings_.filter;

    // 1. Check headroom upward by stepUpHeight
    ShapeCastHit upHit{};
    float actualUp = settings_.stepUpHeight;
    if (world_.queries().shapeCast(
            capsule_,
            WorldTransform{position_, Quat::identity()},
            Vec3::unitY(),
            settings_.stepUpHeight,
            qf,
            upHit)) {
        actualUp = math::max(0.0f, upHit.fraction * settings_.stepUpHeight - settings_.skinWidth);
    }
    if (actualUp <= 0.02f) {
        return false;
    }

    // 2. Sweep forward at elevated height
    const WorldPos raisedPos = position_ + Vec3d{0.0, static_cast<double>(actualUp), 0.0};
    const Vec3 hDir = horizMove * (1.0f / hLen);
    ShapeCastHit fwdHit{};
    float fwdTravel = hLen;
    if (world_.queries().shapeCast(
            capsule_,
            WorldTransform{raisedPos, Quat::identity()},
            hDir,
            hLen,
            qf,
            fwdHit)) {
        if (fwdHit.fraction < 0.05f) {
            return false; // Still immediately blocked at top of step
        }
        fwdTravel = math::max(0.0f, fwdHit.fraction * hLen - settings_.skinWidth);
    }

    // 3. Drop down onto the step top surface
    const WorldPos steppedPos = raisedPos + Vec3d(hDir) * static_cast<double>(fwdTravel);
    ShapeCastHit downHit{};
    if (world_.queries().shapeCast(
            capsule_,
            WorldTransform{steppedPos, Quat::identity()},
            Vec3{0.0f, -1.0f, 0.0f},
            actualUp + settings_.skinWidth,
            qf,
            downHit)) {
        const float minCos = math::detCos(settings_.maxSlopeAngleRad);
        if (downHit.normal.dot(Vec3::unitY()) < minCos) {
            return false;
        }
        const float drop = math::max(0.0f, downHit.fraction * (actualUp + settings_.skinWidth) - settings_.skinWidth);
        const WorldPos finalPos = steppedPos - Vec3d{0.0, static_cast<double>(drop), 0.0};
        outStepHeight = static_cast<float>(finalPos.y - position_.y);
        position_ = finalPos;
        return true;
    }
    return false;
}

void CharacterController::applyDynamicPush(BodyId hitBody, const Vec3& normal, const Vec3& vel, float dt) {
    if (settings_.pushStrength <= 0.0f || !world_.isBodyValid(hitBody)) {
        return;
    }
    if (world_.bodies().motionType[hitBody.index] != MotionType::Dynamic) {
        return;
    }
    const Vec3 pushDir = -normal;
    const float approach = vel.dot(pushDir);
    if (approach > 0.0f) {
        const float impMag = settings_.mass * approach * settings_.pushStrength * math::clamp(dt * 10.0f, 0.05f, 1.0f);
        world_.applyImpulse(hitBody, pushDir * impMag);
    }
}

void CharacterController::update(const Vec3& desiredVelocity, float dt) {
    if (dt <= math::kSmallEpsilon) {
        return;
    }

    // 1. Carry character with moving ground platform (kinematic or dynamic)
    if (groundState_ == GroundState::OnGround && world_.isBodyValid(groundBodyId_)) {
        const auto mt = world_.bodies().motionType[groundBodyId_.index];
        if (mt != MotionType::Static) {
            const Vec3 platV = world_.getBodyLinearVelocity(groundBodyId_);
            position_ += Vec3d(platV) * static_cast<double>(dt);
        }
    }

    // 2. Apply gravity if in air or on steep slope
    velocity_.x = desiredVelocity.x;
    velocity_.z = desiredVelocity.z;
    if (groundState_ == GroundState::OnGround) {
        if (desiredVelocity.y > 0.0f) {
            velocity_.y = desiredVelocity.y; // jump!
            groundState_ = GroundState::InAir;
        } else {
            velocity_.y = 0.0f;
        }
    } else {
        velocity_ += world_.gravity() * dt;
        if (groundState_ == GroundState::OnSteepSlope) {
            // Slide down steep slope
            const float vn = velocity_.dot(groundNormal_);
            if (vn < 0.0f) {
                velocity_ -= groundNormal_ * vn;
            }
        }
    }

    QueryFilter qf{};
    qf.complexity = QueryComplexity::Any;
    qf.filter = settings_.filter;

    // 3. Horizontal collide-and-slide with step-up support
    Vec3 horizDisp{velocity_.x * dt, 0.0f, velocity_.z * dt};
    if (groundState_ == GroundState::OnGround && groundNormal_.y > 0.1f) {
        // Project horizontal movement cleanly along walkable slope plane
        const float slopeDot = horizDisp.dot(groundNormal_);
        if (slopeDot < 0.0f) {
            const float mag = horizDisp.length();
            horizDisp = (horizDisp - groundNormal_ * slopeDot).normalized() * mag;
        }
    }

    Vec3 rem = horizDisp;
    for (int iter = 0; iter < 4; ++iter) {
        const float remLen = rem.length();
        if (remLen <= 1e-5f) break;
        const Vec3 dir = rem * (1.0f / remLen);

        ShapeCastHit hit{};
        if (!world_.queries().shapeCast(
                capsule_,
                WorldTransform{position_, Quat::identity()},
                dir,
                remLen + settings_.skinWidth,
                qf,
                hit)) {
            position_ += Vec3d(rem);
            break;
        }

        const float travel = math::max(0.0f, hit.fraction * (remLen + settings_.skinWidth) - settings_.skinWidth);
        position_ += Vec3d(dir) * static_cast<double>(travel);
        applyDynamicPush(hit.bodyId, hit.normal, velocity_, dt);

        const float leftover = math::max(0.0f, remLen - travel);
        const bool isWall = hit.normal.dot(Vec3::unitY()) < math::detCos(settings_.maxSlopeAngleRad);

        // Attempt stair step-up when grounded and blocked by a wall
        float steppedH = 0.0f;
        if (isWall && groundState_ == GroundState::OnGround && tryStepUp(dir * leftover, steppedH)) {
            break;
        }

        // Slide remaining displacement along hit plane
        rem = dir * leftover;
        rem = rem - hit.normal * rem.dot(hit.normal);
        const float vn = velocity_.dot(hit.normal);
        if (vn < 0.0f) {
            velocity_ -= hit.normal * vn;
        }
    }

    // 4. Vertical motion sweep
    const float vertDisp = velocity_.y * dt;
    if (math::abs(vertDisp) > 1e-5f) {
        const Vec3 vDir = (vertDisp > 0.0f) ? Vec3::unitY() : -Vec3::unitY();
        const float vLen = math::abs(vertDisp);
        ShapeCastHit vHit{};
        if (world_.queries().shapeCast(
                capsule_,
                WorldTransform{position_, Quat::identity()},
                vDir,
                vLen + settings_.skinWidth,
                qf,
                vHit)) {
            const float travel = math::max(0.0f, vHit.fraction * (vLen + settings_.skinWidth) - settings_.skinWidth);
            position_.y += static_cast<double>(vDir.y * travel);
            velocity_.y = 0.0f;
        } else {
            position_.y += static_cast<double>(vertDisp);
        }
    }

    // 5. Refresh ground contact state
    if (velocity_.y <= 0.0f) {
        probeGround();
    } else {
        groundState_ = GroundState::InAir;
        groundBodyId_ = BodyId::invalid();
    }
}

} // namespace cyphys
