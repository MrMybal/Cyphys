#include <CyInsightLib/Macros.hpp>
#include "cyphys/systems/CharacterController.h"
#include "cyphys/world/SavedState.h"
#include "dynamics/PointVelocity.h"
#include "core/Timestep.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace cyphys {

namespace {

// Penetration below this depth is ignored by the overlap recovery (numerical noise of the narrow phase).
constexpr float kDepenetrationSlop = 1e-2f; // cm

} // namespace

CharacterController::CharacterController(
    PhysicsWorld& world,
    const cyskalyr::DVec3& initialPosition,
    const CharacterSettings& settings)
    : world_(world),
      settings_(settings),
      capsule_(settings.radius, settings.halfHeight),
      position_(initialPosition) {
    overlapCandidates_.reserve(16);
    manifoldScratch_.reserve(8);
    probeGround(false);
}

QueryFilter CharacterController::makeQueryFilter() const noexcept {
    QueryFilter qf{};
    qf.complexity = QueryComplexity::Complex;
    qf.filter = settings_.filter;
    return qf;
}

bool CharacterController::isWalkableSupport(
    const ShapeCastHit& hit,
    const cyskalyr::DVec3& castStart,
    float castDistance,
    cyskalyr::Vec3& outNormal) const {
    const float minCos = cyskalyr::cos(settings_.maxSlopeAngleRad);
    const cyskalyr::Vec3 n = cyskalyr::normalizeOr(hit.normal, cyskalyr::Vec3::unitZ(), 1e-6f);
    if (n.z >= minCos) {
        outNormal = n;
        return true;
    }
    if (n.z <= 0.05f) {
        return false; // vertical wall or overhang: never a support
    }

    // Steep normal on the bottom hemisphere: either a steep slope or the edge of a step / ledge, whose contact
    // normal points from the edge to the sphere centre. Validate with a short downward ray just past the
    // contact point (on the far side of the edge): a step top is walkable, a steep slope is not.
    const cyskalyr::Vec3 nh{n.x, n.y, 0.0f};
    const float nhLen = cyskalyr::length(nh);
    if (nhLen <= 1e-6f) {
        return false;
    }
    const cyskalyr::DVec3 sphereCenter = castStart
        + cyskalyr::DVec3{0.0, 0.0, -static_cast<double>(hit.fraction * castDistance) - static_cast<double>(settings_.halfHeight)};
    const cyskalyr::DVec3 contact = sphereCenter - cyskalyr::DVec3(n * settings_.radius);
    const cyskalyr::Vec3 inward = nh * (-1.0f / nhLen);
    const cyskalyr::DVec3 rayOrigin = contact + cyskalyr::DVec3(inward * 2.0f) + cyskalyr::DVec3{0.0, 0.0, 5.0}; // 2 cm past the edge, 5 cm up

    RaycastHit rh{};
    if (world_.queries().raycast(rayOrigin, -cyskalyr::Vec3::unitZ(), 10.0f, makeQueryFilter(), rh)) {
        const cyskalyr::Vec3 rn = cyskalyr::normalizeOr(rh.normal, cyskalyr::Vec3::unitZ(), 1e-6f);
        if (rn.z >= minCos) {
            outNormal = rn;
            return true;
        }
    }
    return false;
}

void CharacterController::probeGround(bool allowSnap) {
    const QueryFilter qf = makeQueryFilter();

    // Short contact probe, extended to the ground-snap distance while the character was grounded (keeps it on
    // descending slopes and small steps down instead of hopping between InAir and OnGround).
    const float contactDist = settings_.skinWidth + 8.0f; // cm
    const float probeDist = allowSnap
        ? settings_.skinWidth + (cyskalyr::max)(8.0f, settings_.groundSnapDistance)
        : contactDist;
    ShapeCastHit hit{};
    if (world_.queries().shapeCast(
            capsule_,
            cyskalyr::WorldRigidTransform{position_, cyskalyr::Quat::identity()},
            cyskalyr::Vec3{0.0f, 0.0f, -1.0f},
            probeDist,
            qf,
            hit)) {
        const float hitDist = hit.fraction * probeDist;
        cyskalyr::Vec3 supportNormal = cyskalyr::Vec3::unitZ();
        const bool walkable = isWalkableSupport(hit, position_, probeDist, supportNormal);
        if (walkable) {
            groundNormal_ = supportNormal;
            groundBodyId_ = hit.bodyId;
            groundMaterialSlot_ = hit.materialSlotId;
            groundState_ = GroundState::OnGround;
            const float drop = (cyskalyr::max)(0.0f, hitDist - settings_.skinWidth);
            position_.z -= static_cast<double>(drop);
            return;
        }
        if (hitDist <= contactDist) {
            groundNormal_ = cyskalyr::normalizeOr(hit.normal, cyskalyr::Vec3::unitZ(), 1e-6f);
            groundBodyId_ = hit.bodyId;
            groundMaterialSlot_ = hit.materialSlotId;
            groundState_ = GroundState::OnSteepSlope;
            return;
        }
    }
    groundState_ = GroundState::InAir;
    groundNormal_ = cyskalyr::Vec3::unitZ();
    groundBodyId_ = BodyId::invalid();
    groundMaterialSlot_ = 0;
}

bool CharacterController::depenetrate() {
    const auto& bodies = std::as_const(world_).bodies();
    bool moved = false;
    for (uint32_t iter = 0; iter < settings_.depenetrationIterations; ++iter) {
        const cyskalyr::WorldRigidTransform tf{position_, cyskalyr::Quat::identity()};
        const cyskalyr::DAabb box = cyskalyr::inflated(cyskalyr::transformed(tf, capsule_.localBounds()), static_cast<double>(settings_.skinWidth));
        overlapCandidates_.clear();
        world_.queries().queryAabb(kAllBroadPhaseLayers, box, [this](BodyId id) {
            overlapCandidates_.push_back(id);
        });
        std::sort(overlapCandidates_.begin(), overlapCandidates_.end(),
                  [](BodyId a, BodyId b) { return a.index < b.index; });
        overlapCandidates_.erase(std::unique(overlapCandidates_.begin(), overlapCandidates_.end()), overlapCandidates_.end());

        bool corrected = false;
        for (BodyId id : overlapCandidates_) {
            if (!bodies.isValid(id)) continue;
            const uint32_t idx = id.index;
            if (bodies.isTrigger[idx] != 0) continue;
            if (CollisionFilter::evaluatePair(settings_.filter, bodies.filters[idx]) != CollisionResponse::Block) continue;
            // Same shape selection as the sweeps (QueryComplexity::Complex): complex first, then simple.
            const Shape* shape = bodies.complexShapes[idx] ? bodies.complexShapes[idx].get() : bodies.shapes[idx].get();
            if (!shape) continue;

            const cyskalyr::DVec3 capsuleOrigin = position_;
            const cyskalyr::RigidTransform tfCapsule{cyskalyr::Vec3::zero(), cyskalyr::Quat::identity()};
            const cyskalyr::RigidTransform tfBody{cyskalyr::toCameraRelative(bodies.positionAt(idx), capsuleOrigin), bodies.rotationAt(idx)};
            manifoldScratch_.clear();
            collideShapes(capsule_, tfCapsule, *shape, tfBody, 0.0f, manifoldScratch_);

            float depth = 0.0f;
            cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
            for (const ContactManifold& m : manifoldScratch_) {
                for (uint8_t p = 0; p < m.pointCount; ++p) {
                    const float d = -m.points[p].separation;
                    if (d > depth) {
                        depth = d;
                        normal = m.normal; // from the capsule (A) toward the body (B)
                    }
                }
            }
            if (depth > kDepenetrationSlop) {
                // Minimum translation out of the body, plus the skin so that the following sweeps start clear.
                position_ -= cyskalyr::DVec3(cyskalyr::normalizeOr(normal, cyskalyr::Vec3::unitZ(), 1e-6f) * (depth + settings_.skinWidth));
                const float vn = cyskalyr::dot(velocity_, normal);
                if (vn > 0.0f) {
                    velocity_ -= normal * vn;
                }
                corrected = true;
                moved = true;
            }
        }
        if (!corrected) break;
    }
    return moved;
}

bool CharacterController::tryStepUp(const cyskalyr::Vec3& horizMove, float& outStepHeight) {
    const float hLen = cyskalyr::length(horizMove);
    if (hLen <= kLengthEpsilon || settings_.stepUpHeight <= 0.0f) {
        return false;
    }

    const QueryFilter qf = makeQueryFilter();

    // 1. Check headroom upward by stepUpHeight
    ShapeCastHit upHit{};
    float actualUp = settings_.stepUpHeight;
    if (world_.queries().shapeCast(
            capsule_,
            cyskalyr::WorldRigidTransform{position_, cyskalyr::Quat::identity()},
            cyskalyr::Vec3::unitZ(),
            settings_.stepUpHeight,
            qf,
            upHit)) {
        actualUp = (cyskalyr::max)(0.0f, upHit.fraction * settings_.stepUpHeight - settings_.skinWidth);
    }
    if (actualUp <= 2.0f) { // cm
        return false;
    }

    // 2. Sweep forward at elevated height
    const cyskalyr::DVec3 raisedPos = position_ + cyskalyr::DVec3{0.0, 0.0, static_cast<double>(actualUp)};
    const cyskalyr::Vec3 hDir = horizMove * (1.0f / hLen);
    ShapeCastHit fwdHit{};
    float fwdTravel = hLen;
    if (world_.queries().shapeCast(
            capsule_,
            cyskalyr::WorldRigidTransform{raisedPos, cyskalyr::Quat::identity()},
            hDir,
            hLen + settings_.skinWidth,
            qf,
            fwdHit)) {
        fwdTravel = (cyskalyr::max)(0.0f, fwdHit.fraction * (hLen + settings_.skinWidth) - settings_.skinWidth);
        if (fwdTravel <= 0.05f * hLen) {
            return false; // Still immediately blocked at top of step (a wall, not a step)
        }
    }

    // 3. Drop down onto the step. The landing contact may be the step edge itself (the capsule then rides up
    //    over the nose of the step frame after frame); isWalkableSupport validates edges with a downward ray
    //    instead of rejecting them for their steep contact normal.
    const cyskalyr::DVec3 steppedPos = raisedPos + cyskalyr::DVec3(hDir) * static_cast<double>(fwdTravel);
    const float downDist = actualUp + settings_.skinWidth;
    ShapeCastHit downHit{};
    if (!world_.queries().shapeCast(
            capsule_,
            cyskalyr::WorldRigidTransform{steppedPos, cyskalyr::Quat::identity()},
            cyskalyr::Vec3{0.0f, 0.0f, -1.0f},
            downDist,
            qf,
            downHit)) {
        return false; // nothing under the raised position (gap): let the regular slide handle it
    }
    cyskalyr::Vec3 supportNormal = cyskalyr::Vec3::unitZ();
    if (downHit.fraction <= 0.0f || !isWalkableSupport(downHit, steppedPos, downDist, supportNormal)) {
        return false;
    }
    const float drop = (cyskalyr::max)(0.0f, downHit.fraction * downDist - settings_.skinWidth);
    const cyskalyr::DVec3 finalPos = steppedPos - cyskalyr::DVec3{0.0, 0.0, static_cast<double>(drop)};
    outStepHeight = static_cast<float>(finalPos.z - position_.z);
    if (outStepHeight < -settings_.skinWidth) {
        return false; // the "step" went down: not a step-up
    }
    position_ = finalPos;
    groundNormal_ = supportNormal;
    return true;
}

void CharacterController::applyDynamicPush(BodyId hitBody, const cyskalyr::Vec3& normal, const cyskalyr::Vec3& vel, float dt) {
    if (settings_.pushStrength <= 0.0f || !world_.isBodyValid(hitBody)) {
        return;
    }
    if (std::as_const(world_).bodies().motionType[hitBody.index] != MotionType::Dynamic) {
        return;
    }
    // Never push the body the character stands on: it already carries the character (step 1 of update()),
    // and pushing it as well feeds the push back into the carry, so a crate walked onto ran away.
    if (groundState_ == GroundState::OnGround && hitBody == groundBodyId_) {
        return;
    }
    const cyskalyr::Vec3 pushDir = -normal;
    const float approach = cyskalyr::dot(vel, pushDir);
    const float closing = approach - cyskalyr::dot(world_.getBodyLinearVelocity(hitBody), pushDir);
    if (approach > 0.0f && closing > 0.0f) {
        // What the character can push with, and no more than what brings the body to its speed.
        const float strength = settings_.mass * approach * settings_.pushStrength * cyskalyr::clamp(dt * 10.0f, 0.05f, 1.0f);
        const float invMassSum = std::as_const(world_).bodies().invMass[hitBody.index] + 1.0f / (cyskalyr::max)(settings_.mass, 1e-3f);
        world_.applyImpulse(hitBody, pushDir * (cyskalyr::min)(strength, closing / invMassSum));
    }
}

void CharacterController::update(const cyskalyr::Vec3& desiredVelocity, float dt) {
    CYI_SCOPE("Cyphys/Character/update");
    if (!isTimestep(dt)) {
        return;
    }

    // 0. Overlap recovery: a body that moved into the capsule (or a teleport into geometry) would make every
    //    sweep start in contact (fraction 0) and the character would stick or tunnel.
    depenetrate();

    // 1. Carry the character with the platform it stands on (kinematic or dynamic): its feet go where the point of the
    //    platform under them goes, turning with it. A straight step along the velocity of that point would leave the
    //    circle a little at every update, and end off the turntable.
    if (groundState_ == GroundState::OnGround && world_.isBodyValid(groundBodyId_)) {
        const auto mt = std::as_const(world_).bodies().motionType[groundBodyId_.index];
        if (mt != MotionType::Static) {
            const auto& bodies = std::as_const(world_).bodies();
            const uint32_t ground = groundBodyId_.index;
            const cyskalyr::DVec3 feet = position_
                - cyskalyr::DVec3(groundNormal_ * settings_.radius + cyskalyr::Vec3{0.0f, 0.0f, settings_.halfHeight});
            const cyskalyr::Vec3 arm(feet - centerOfMass(bodies, ground));
            const cyskalyr::Quat turn = cyskalyr::integrateRotation(cyskalyr::Quat::identity(), bodies.angularVelocityAt(ground), dt);
            position_ += cyskalyr::DVec3(bodies.linearVelocityAt(ground) * dt + (cyskalyr::rotate(turn, arm) - arm));
        }
    }

    // 2. Apply gravity if in air or on steep slope
    const bool wasGrounded = groundState_ == GroundState::OnGround;
    velocity_.x = desiredVelocity.x;
    velocity_.y = desiredVelocity.y;
    if (groundState_ == GroundState::OnGround) {
        if (desiredVelocity.z > 0.0f) {
            velocity_.z = desiredVelocity.z; // jump!
            groundState_ = GroundState::InAir;
        } else {
            velocity_.z = 0.0f;
        }
    } else {
        velocity_ += world_.gravity() * dt;
        if (groundState_ == GroundState::OnSteepSlope) {
            // Slide down steep slope
            const float vn = cyskalyr::dot(velocity_, groundNormal_);
            if (vn < 0.0f) {
                velocity_ -= groundNormal_ * vn;
            }
        }
    }

    const QueryFilter qf = makeQueryFilter();

    // 3. Horizontal collide-and-slide with step-up support
    cyskalyr::Vec3 horizDisp{velocity_.x * dt, velocity_.y * dt, 0.0f};
    if (groundState_ == GroundState::OnGround && groundNormal_.z > 0.1f) {
        // Move along the walkable ground plane, uphill *and* downhill (keeping the requested speed), so the
        // character hugs descending slopes instead of walking off them horizontally.
        const float slopeDot = cyskalyr::dot(horizDisp, groundNormal_);
        const float mag = cyskalyr::length(horizDisp);
        if (mag > kLengthEpsilon && cyskalyr::abs(slopeDot) > kLengthEpsilon) {
            horizDisp = cyskalyr::normalizeOr(horizDisp - groundNormal_ * slopeDot, horizDisp * (1.0f / mag), 1e-6f) * mag;
        }
    }

    bool stepTried = false;
    cyskalyr::Vec3 rem = horizDisp;
    for (int iter = 0; iter < 4; ++iter) {
        const float remLen = cyskalyr::length(rem);
        if (remLen <= 1e-3f) break; // cm
        const cyskalyr::Vec3 dir = rem * (1.0f / remLen);

        ShapeCastHit hit{};
        if (!world_.queries().shapeCast(
                capsule_,
                cyskalyr::WorldRigidTransform{position_, cyskalyr::Quat::identity()},
                dir,
                remLen + settings_.skinWidth,
                qf,
                hit)) {
            position_ += cyskalyr::DVec3(rem);
            break;
        }

        const float travel = (cyskalyr::max)(0.0f, hit.fraction * (remLen + settings_.skinWidth) - settings_.skinWidth);
        position_ += cyskalyr::DVec3(dir) * static_cast<double>(travel);
        applyDynamicPush(hit.bodyId, hit.normal, velocity_, dt);

        const float leftover = (cyskalyr::max)(0.0f, remLen - travel);
        const bool isWall = cyskalyr::dot(hit.normal, cyskalyr::Vec3::unitZ()) < cyskalyr::cos(settings_.maxSlopeAngleRad);

        // Attempt stair step-up when grounded and blocked by a wall (at most once per update: 3 casts)
        float steppedH = 0.0f;
        if (isWall && !stepTried && groundState_ == GroundState::OnGround) {
            stepTried = true;
            const cyskalyr::Vec3 horizLeft{dir.x * leftover, dir.y * leftover, 0.0f};
            if (tryStepUp(horizLeft, steppedH)) {
                break;
            }
        }

        // Slide remaining displacement along hit plane
        rem = dir * leftover;
        rem = rem - hit.normal * cyskalyr::dot(rem, hit.normal);
        const float vn = cyskalyr::dot(velocity_, hit.normal);
        if (vn < 0.0f) {
            velocity_ -= hit.normal * vn;
        }
    }

    // 4. Vertical motion sweep
    const float vertDisp = velocity_.z * dt;
    if (cyskalyr::abs(vertDisp) > 1e-3f) { // cm
        const cyskalyr::Vec3 vDir = (vertDisp > 0.0f) ? cyskalyr::Vec3::unitZ() : -cyskalyr::Vec3::unitZ();
        const float vLen = cyskalyr::abs(vertDisp);
        ShapeCastHit vHit{};
        if (world_.queries().shapeCast(
                capsule_,
                cyskalyr::WorldRigidTransform{position_, cyskalyr::Quat::identity()},
                vDir,
                vLen + settings_.skinWidth,
                qf,
                vHit)) {
            const float travel = (cyskalyr::max)(0.0f, vHit.fraction * (vLen + settings_.skinWidth) - settings_.skinWidth);
            position_.z += static_cast<double>(vDir.z * travel);
            velocity_.z = 0.0f;
        } else {
            position_.z += static_cast<double>(vertDisp);
        }
    }

    // 5. Refresh ground contact state (snapping down while walking, never while jumping)
    if (velocity_.z <= 0.0f) {
        probeGround(wasGrounded && groundState_ == GroundState::OnGround);
    } else {
        groundState_ = GroundState::InAir;
        groundBodyId_ = BodyId::invalid();
        groundMaterialSlot_ = 0;
    }
}

namespace {

constexpr uint32_t kCharacterState = 0x52414843u; // "CHAR"

} // namespace

void CharacterController::saveState(StateWriter& out) const {
    out.begin(kCharacterState);
    out(position_);
    out(velocity_);
    out(groundState_);
    out(groundNormal_);
    out(groundBodyId_);
    out(groundMaterialSlot_);
}

Status CharacterController::restoreState(StateReader& in) {
    cyskalyr::DVec3 position = cyskalyr::DVec3::zero();
    cyskalyr::Vec3 velocity = cyskalyr::Vec3::zero();
    GroundState groundState = GroundState::InAir;
    cyskalyr::Vec3 groundNormal = cyskalyr::Vec3::unitZ();
    BodyId groundBody = BodyId::invalid();
    uint16_t groundMaterial = 0;
    if (in.begin(kCharacterState)) {
        in(position);
        in(velocity);
        in(groundState);
        in(groundNormal);
        in(groundBody);
        in(groundMaterial);
        if (static_cast<uint32_t>(groundState) > static_cast<uint32_t>(GroundState::OnSteepSlope) || !cyskalyr::isFinite(position)) {
            in.fail();
        }
    }
    if (in.ok()) {
        position_ = position;
        velocity_ = velocity;
        groundState_ = groundState;
        groundNormal_ = groundNormal;
        groundBodyId_ = groundBody;
        groundMaterialSlot_ = groundMaterial;
    }
    return in.status();
}

} // namespace cyphys
