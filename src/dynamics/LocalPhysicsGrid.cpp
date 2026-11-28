#include "cyphys/dynamics/LocalPhysicsGrid.h"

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
    if (dt <= math::kSmallEpsilon) {
        return;
    }

    // 1. Advance grid's global LWC position & orientation in double precision
    linearVelocity_ += linearAcceleration_ * dt;
    transform_.position += Vec3d(linearVelocity_) * static_cast<double>(dt);
    if (angularVelocity_.lengthSq() > math::kSmallEpsilon) {
        transform_.rotation = transform_.rotation.integrate(angularVelocity_, dt);
    }

    // 2. Apply optional fictitious inertial acceleration (-R_grid^T * a_grid) inside the local world
    const Vec3 localInertial = -transform_.rotation.rotateInv(linearAcceleration_) * inertialTransferFactor_;
    localWorld_.setGravity(localGravity_ + localInertial);

    // 3. Step local world centered at (0, 0, 0) for full float32 precision even at 10^8 km & 20 km/s!
    localWorld_.step(dt);
}

WorldTransform LocalPhysicsGrid::localToWorld(const WorldTransform& localTf) const noexcept {
    return WorldTransform{
        transform_.transformPoint(localTf.position),
        (transform_.rotation * localTf.rotation).normalized(),
    };
}

WorldTransform LocalPhysicsGrid::worldToLocal(const WorldTransform& worldTf) const noexcept {
    return WorldTransform{
        transform_.inverseTransformPointDouble(worldTf.position),
        (transform_.rotation.conjugate() * worldTf.rotation).normalized(),
    };
}

Vec3 LocalPhysicsGrid::localVelocityToWorld(const Vec3& localPos, const Vec3& localVel) const noexcept {
    const Vec3 rWorld = transform_.rotation.rotate(localPos);
    return linearVelocity_ + angularVelocity_.cross(rWorld) + transform_.rotation.rotate(localVel);
}

Vec3 LocalPhysicsGrid::worldVelocityToLocal(const WorldPos& worldPos, const Vec3& worldVel) const noexcept {
    const Vec3 rWorld = (worldPos - transform_.position).toFloat();
    const Vec3 relWorldVel = worldVel - linearVelocity_ - angularVelocity_.cross(rWorld);
    return transform_.rotation.rotateInv(relWorldVel);
}

BodyId LocalPhysicsGrid::transferBodyToWorld(BodyId localBodyId, PhysicsWorld& globalWorld) {
    if (!localWorld_.isBodyValid(localBodyId)) {
        return BodyId::invalid();
    }
    const auto& src = localWorld_.bodies();
    const uint32_t idx = localBodyId.index;
    const WorldTransform localTf{src.positionAt(idx), src.rotationAt(idx)};
    const Vec3 localVel = src.linearVelocityAt(idx);
    const Vec3 localAngVel = src.angularVelocityAt(idx);

    BodyDesc desc{};
    desc.motionType = src.motionType[idx];
    desc.transform = localToWorld(localTf);
    desc.linearVelocity = localVelocityToWorld(localTf.position.toFloat(), localVel);
    desc.angularVelocity = angularVelocity_ + transform_.rotation.rotate(localAngVel);
    desc.shape = src.shapes[idx];
    desc.complexShape = src.complexShapes[idx];
    desc.visibilityShape = src.visibilityShapes[idx];
    desc.material = src.materials[idx];
    desc.filter = src.filters[idx];
    desc.massOverride = (src.invMass[idx] > math::kSmallEpsilon) ? (1.0f / src.invMass[idx]) : 0.0f;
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
    const auto& src = globalWorld.bodies();
    const uint32_t idx = globalBodyId.index;
    const WorldTransform worldTf{src.positionAt(idx), src.rotationAt(idx)};
    const Vec3 worldVel = src.linearVelocityAt(idx);
    const Vec3 worldAngVel = src.angularVelocityAt(idx);

    BodyDesc desc{};
    desc.motionType = src.motionType[idx];
    desc.transform = worldToLocal(worldTf);
    desc.linearVelocity = worldVelocityToLocal(worldTf.position, worldVel);
    desc.angularVelocity = transform_.rotation.rotateInv(worldAngVel - angularVelocity_);
    desc.shape = src.shapes[idx];
    desc.complexShape = src.complexShapes[idx];
    desc.visibilityShape = src.visibilityShapes[idx];
    desc.material = src.materials[idx];
    desc.filter = src.filters[idx];
    desc.massOverride = (src.invMass[idx] > math::kSmallEpsilon) ? (1.0f / src.invMass[idx]) : 0.0f;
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

} // namespace cyphys
