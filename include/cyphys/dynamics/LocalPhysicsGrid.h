#pragma once

#include "cyphys/core/Units.h"
#include "cyphys/core/Types.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>
#include "cyphys/world/PhysicsWorld.h"

#include <memory>

namespace cyphys {

struct LocalGridConfig {
    cyskalyr::WorldRigidTransform initialTransform = cyskalyr::WorldRigidTransform::identity();
    cyskalyr::Vec3 initialLinearVelocity = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 initialAngularVelocity = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 localGravity{0.0f, 0.0f, -kStandardGravity}; // cm/s^2
    /// Fraction [0..1] of ship linear acceleration transferred as fictitious inertial force inside the grid.
    float inertialTransferFactor = 1.0f;
    PhysicsWorldConfig worldConfig{};
};

/// Nested moving physics reference frame (spaceship, train, elevator) operating in LWC double coordinates.
/// Bodies inside simulate cleanly in local coordinates centered at (0,0,0) regardless of ship speed or distance (10^8 km).
class LocalPhysicsGrid {
public:
    explicit LocalPhysicsGrid(const LocalGridConfig& config = {});

    [[nodiscard]] const cyskalyr::WorldRigidTransform& gridTransform() const noexcept { return transform_; }
    [[nodiscard]] const cyskalyr::Vec3& gridLinearVelocity() const noexcept { return linearVelocity_; }
    [[nodiscard]] const cyskalyr::Vec3& gridAngularVelocity() const noexcept { return angularVelocity_; }
    [[nodiscard]] const cyskalyr::Vec3& gridLinearAcceleration() const noexcept { return linearAcceleration_; }
    [[nodiscard]] const cyskalyr::Vec3& gridAngularAcceleration() const noexcept { return angularAcceleration_; }

    void setGridTransform(const cyskalyr::WorldRigidTransform& tf) noexcept { transform_ = tf; }
    void setGridLinearVelocity(const cyskalyr::Vec3& v) noexcept { linearVelocity_ = v; }
    /// Angular velocity of the grid, in world axes (rad/s).
    void setGridAngularVelocity(const cyskalyr::Vec3& w) noexcept { angularVelocity_ = w; }
    void setGridLinearAcceleration(const cyskalyr::Vec3& a) noexcept { linearAcceleration_ = a; }
    /// Angular acceleration of the grid, in world axes (rad/s^2); integrated into the angular velocity by step().
    void setGridAngularAcceleration(const cyskalyr::Vec3& a) noexcept { angularAcceleration_ = a; }

    /// Advances the grid's global LWC transform and steps its internal local PhysicsWorld.
    /// Inside the grid every awake dynamic body receives the fictitious forces of the non-inertial frame
    /// (scaled by inertialTransferFactor): -m [a_grid + w x (w x r) + 2 w x v + alpha x r], r being the center of
    /// mass relative to the grid pivot (local origin) and v the grid-relative velocity, all in grid axes.
    void step(float dt);

    [[nodiscard]] PhysicsWorld& localWorld() noexcept { return localWorld_; }
    [[nodiscard]] const PhysicsWorld& localWorld() const noexcept { return localWorld_; }

    /// Coordinate conversions between grid-local space and global LWC world space.
    [[nodiscard]] cyskalyr::WorldRigidTransform localToWorld(const cyskalyr::WorldRigidTransform& localTf) const noexcept;
    [[nodiscard]] cyskalyr::WorldRigidTransform worldToLocal(const cyskalyr::WorldRigidTransform& worldTf) const noexcept;
    [[nodiscard]] cyskalyr::Vec3 localVelocityToWorld(const cyskalyr::Vec3& localPos, const cyskalyr::Vec3& localVel) const noexcept;
    [[nodiscard]] cyskalyr::Vec3 worldVelocityToLocal(const cyskalyr::DVec3& worldPos, const cyskalyr::Vec3& worldVel) const noexcept;

    /// Seamlessly transfers a body from this LocalPhysicsGrid out into the global PhysicsWorld (e.g. exiting an airlock).
    [[nodiscard]] BodyId transferBodyToWorld(BodyId localBodyId, PhysicsWorld& globalWorld);

    /// Seamlessly transfers a body from the global PhysicsWorld into this LocalPhysicsGrid (e.g. entering a hangar).
    [[nodiscard]] BodyId transferBodyFromWorld(BodyId globalBodyId, PhysicsWorld& globalWorld);

    /// See SavedState: the motion of the grid and its world. A restore that fails changes nothing.
    void saveState(StateWriter& out) const;
    [[nodiscard]] Status restoreState(StateReader& in);

private:
    cyskalyr::WorldRigidTransform transform_ = cyskalyr::WorldRigidTransform::identity();
    cyskalyr::Vec3 linearVelocity_ = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 angularVelocity_ = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 linearAcceleration_ = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 angularAcceleration_ = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 localGravity_{0.0f, 0.0f, -kStandardGravity};
    float inertialTransferFactor_ = 1.0f;
    PhysicsWorld localWorld_;
};

} // namespace cyphys
