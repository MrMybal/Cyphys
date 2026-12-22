#include <CyInsightLib/Macros.hpp>
#include "cyphys/dynamics/LocalPhysicsGrid.h"
#include "cyphys/world/SavedState.h"

#include <utility>

namespace cyphys {

LocalPhysicsGrid::LocalPhysicsGrid(const LocalGridConfig& config)
    : transform_(config.initialTransform),
      linearVelocity_(config.initialLinearVelocity),
      angularVelocity_(config.initialAngularVelocity),
      localGravity_(config.localGravity),
      inertialTransferFactor_(config.inertialTransferFactor),
      localWorld_(config.worldConfig) {
    localWorld_.setGravity(localGravity_);
}

void LocalPhysicsGrid::step(float dt) {
    CYI_SCOPE("Cyphys/Grid/step");
    if (dt <= 1e-12f) {
        return;
    }

    // 0. Rotating-frame fictitious forces (centrifugal, Coriolis, Euler) from the grid state at the start of the
    //    step, in grid axes: a = -[w x (w x r) + 2 w x v + alpha x r], r = COM relative to the grid pivot (local
    //    origin), v = grid-relative COM velocity. Consistent with localVelocityToWorld (v_world = v_grid + w x r).
    const cyskalyr::Vec3 omegaL = cyskalyr::inverseRotate(transform_.rotation, angularVelocity_);
    const cyskalyr::Vec3 alphaL = cyskalyr::inverseRotate(transform_.rotation, angularAcceleration_);
    if (inertialTransferFactor_ != 0.0f && (cyskalyr::lengthSquared(omegaL) > 0.0f || cyskalyr::lengthSquared(alphaL) > 0.0f)) {
        BodyStorage& b = localWorld_.bodies();
        const uint32_t n = b.slotCount();
        for (uint32_t i = 0; i < n; ++i) {
            if (!b.alive[i] || b.motionType[i] != MotionType::Dynamic || b.sleeping[i] || b.invMass[i] <= 0.0f) {
                continue;
            }
            const cyskalyr::Vec3 r = cyskalyr::Vec3(b.positionAt(i)) + cyskalyr::rotate(b.rotationAt(i), b.localCom[i]);
            const cyskalyr::Vec3 v = b.linearVelocityAt(i);
            const cyskalyr::Vec3 a = -(cyskalyr::cross(omegaL, cyskalyr::cross(omegaL, r)) + cyskalyr::cross(omegaL, v) * 2.0f + cyskalyr::cross(alphaL, r))
                         * inertialTransferFactor_;
            const float mass = 1.0f / b.invMass[i];
            // Written directly (not applyForce) so that the forces never wake sleeping bodies.
            b.forceX[i] += a.x * mass;
            b.forceY[i] += a.y * mass;
            b.forceZ[i] += a.z * mass;
        }
    }

    // 1. Advance grid's global LWC position & orientation in double precision
    linearVelocity_ += linearAcceleration_ * dt;
    angularVelocity_ += angularAcceleration_ * dt;
    transform_.translation += cyskalyr::DVec3(linearVelocity_) * static_cast<double>(dt);
    if (cyskalyr::lengthSquared(angularVelocity_) > 1e-12f) {
        transform_.rotation = cyskalyr::integrateRotation(transform_.rotation, angularVelocity_, dt);
    }

    // 2. Apply optional fictitious inertial acceleration (-R_grid^T * a_grid) inside the local world
    const cyskalyr::Vec3 localInertial = -cyskalyr::inverseRotate(transform_.rotation, linearAcceleration_) * inertialTransferFactor_;
    localWorld_.setGravity(localGravity_ + localInertial);

    // 3. Step local world centered at (0, 0, 0) for full float32 precision even at 10^8 km & 20 km/s!
    localWorld_.step(dt);
}

// The grid is a frame for the poses inside it, whose f64 translations may be far from its centre: its rotation
// brought back to unit length in f64 (widened()) keeps localToWorld and worldToLocal inverse to each other there.
// The products are not renormalised by CySkalyr: Cyphys does it on the stored pose.
cyskalyr::WorldRigidTransform LocalPhysicsGrid::localToWorld(const cyskalyr::WorldRigidTransform& localTf) const noexcept {
    const cyskalyr::DRigidTransform frame = transform_.widened();
    return cyskalyr::normalizedOr(frame * localTf, cyskalyr::Quat::identity(), 1e-6f);
}

cyskalyr::WorldRigidTransform LocalPhysicsGrid::worldToLocal(const cyskalyr::WorldRigidTransform& worldTf) const noexcept {
    const cyskalyr::DRigidTransform frame = transform_.widened();
    return cyskalyr::normalizedOr(cyskalyr::relativeToFrame(worldTf, frame), cyskalyr::Quat::identity(), 1e-6f);
}

cyskalyr::Vec3 LocalPhysicsGrid::localVelocityToWorld(const cyskalyr::Vec3& localPos, const cyskalyr::Vec3& localVel) const noexcept {
    const cyskalyr::Vec3 rWorld = cyskalyr::rotate(transform_.rotation, localPos);
    return linearVelocity_ + cyskalyr::cross(angularVelocity_, rWorld) + cyskalyr::rotate(transform_.rotation, localVel);
}

cyskalyr::Vec3 LocalPhysicsGrid::worldVelocityToLocal(const cyskalyr::DVec3& worldPos, const cyskalyr::Vec3& worldVel) const noexcept {
    const cyskalyr::Vec3 rWorld = cyskalyr::Vec3(worldPos - transform_.translation);
    const cyskalyr::Vec3 relWorldVel = worldVel - linearVelocity_ - cyskalyr::cross(angularVelocity_, rWorld);
    return cyskalyr::inverseRotate(transform_.rotation, relWorldVel);
}

BodyId LocalPhysicsGrid::transferBodyToWorld(BodyId localBodyId, PhysicsWorld& globalWorld) {
    if (!localWorld_.isBodyValid(localBodyId)) {
        return BodyId::invalid();
    }
    const auto& src = std::as_const(localWorld_).bodies();
    const uint32_t idx = localBodyId.index;
    const cyskalyr::WorldRigidTransform localTf{src.positionAt(idx), src.rotationAt(idx)};
    const cyskalyr::Vec3 localVel = src.linearVelocityAt(idx);
    const cyskalyr::Vec3 localAngVel = src.angularVelocityAt(idx);

    BodyDesc desc{};
    desc.motionType = src.motionType[idx];
    desc.transform = localToWorld(localTf);
    desc.linearVelocity = localVelocityToWorld(cyskalyr::Vec3(localTf.translation), localVel);
    desc.angularVelocity = angularVelocity_ + cyskalyr::rotate(transform_.rotation, localAngVel);
    desc.shape = src.shapes[idx];
    desc.complexShape = src.complexShapes[idx];
    desc.visibilityShape = src.visibilityShapes[idx];
    desc.material = src.materials[idx];
    desc.filter = src.filters[idx];
    desc.massOverride = (src.invMass[idx] > 1e-12f) ? (1.0f / src.invMass[idx]) : 0.0f;
    desc.linearDamping = src.linearDamping[idx];
    desc.angularDamping = src.angularDamping[idx];
    desc.gravityFactor = src.gravityFactor[idx];
    desc.allowSleep = src.allowSleep[idx] != 0;
    desc.enableCcd = src.ccdEnabled[idx] != 0;
    desc.isTrigger = src.isTrigger[idx] != 0;
    desc.userData = src.userData[idx];

    localWorld_.destroyBody(localBodyId);
    return globalWorld.createBody(desc);
}

BodyId LocalPhysicsGrid::transferBodyFromWorld(BodyId globalBodyId, PhysicsWorld& globalWorld) {
    if (!globalWorld.isBodyValid(globalBodyId)) {
        return BodyId::invalid();
    }
    const auto& src = std::as_const(globalWorld).bodies();
    const uint32_t idx = globalBodyId.index;
    const cyskalyr::WorldRigidTransform worldTf{src.positionAt(idx), src.rotationAt(idx)};
    const cyskalyr::Vec3 worldVel = src.linearVelocityAt(idx);
    const cyskalyr::Vec3 worldAngVel = src.angularVelocityAt(idx);

    BodyDesc desc{};
    desc.motionType = src.motionType[idx];
    desc.transform = worldToLocal(worldTf);
    desc.linearVelocity = worldVelocityToLocal(worldTf.translation, worldVel);
    desc.angularVelocity = cyskalyr::inverseRotate(transform_.rotation, worldAngVel - angularVelocity_);
    desc.shape = src.shapes[idx];
    desc.complexShape = src.complexShapes[idx];
    desc.visibilityShape = src.visibilityShapes[idx];
    desc.material = src.materials[idx];
    desc.filter = src.filters[idx];
    desc.massOverride = (src.invMass[idx] > 1e-12f) ? (1.0f / src.invMass[idx]) : 0.0f;
    desc.linearDamping = src.linearDamping[idx];
    desc.angularDamping = src.angularDamping[idx];
    desc.gravityFactor = src.gravityFactor[idx];
    desc.allowSleep = src.allowSleep[idx] != 0;
    desc.enableCcd = src.ccdEnabled[idx] != 0;
    desc.isTrigger = src.isTrigger[idx] != 0;
    desc.userData = src.userData[idx];

    globalWorld.destroyBody(globalBodyId);
    return localWorld_.createBody(desc);
}

namespace {

constexpr uint32_t kGridState = 0x44495247u; // "GRID"

} // namespace

void LocalPhysicsGrid::saveState(StateWriter& out) const {
    out.begin(kGridState);
    out(transform_);
    out(linearVelocity_);
    out(angularVelocity_);
    out(linearAcceleration_);
    out(angularAcceleration_);
    localWorld_.saveState(out);
}

Status LocalPhysicsGrid::restoreState(StateReader& in) {
    if (!in.begin(kGridState)) return in.status();
    cyskalyr::WorldRigidTransform transform = cyskalyr::WorldRigidTransform::identity();
    cyskalyr::Vec3 motion[4];
    in(transform);
    for (cyskalyr::Vec3& v : motion) in(v);
    if (!cyskalyr::isFinite(transform.translation) || !cyskalyr::isFinite(transform.rotation)) in.fail();
    if (Status inside = localWorld_.restoreState(in); !inside.ok()) return inside;
    transform_ = transform;
    linearVelocity_ = motion[0];
    angularVelocity_ = motion[1];
    linearAcceleration_ = motion[2];
    angularAcceleration_ = motion[3];
    return in.status();
}

} // namespace cyphys
