#pragma once

// Cyphys' rigid poses: the last of its own maths types, kept until CySkalyr 0.9.0 publishes its rigid
// transforms (cyskalyr::RigidTransform, WorldRigidTransform), which will replace them.

#include <cyskalyr/geom/Aabb.h>
#include <cyskalyr/linear/Mat3.h>
#include <cyskalyr/linear/Quat.h>
#include <cyskalyr/linear/Transform.h>
#include <cyskalyr/linear/Vec3.h>
#include <cyskalyr/lwc/WorldCoords.h>

#include "cyphys/core/FpStrictBegin.h"

namespace cyphys {

/// Rigid pose in f32 (no scale): a body or shape frame relative to a nearby origin.
struct Transform {
    cyskalyr::Vec3 position{};
    cyskalyr::Quat rotation{};

    [[nodiscard]] static constexpr Transform identity() noexcept {
        return {cyskalyr::Vec3::zero(), cyskalyr::Quat::identity()};
    }

    [[nodiscard]] cyskalyr::Vec3 transformPoint(const cyskalyr::Vec3& p) const noexcept {
        return position + cyskalyr::rotate(rotation, p);
    }

    [[nodiscard]] cyskalyr::Vec3 inverseTransformPoint(const cyskalyr::Vec3& p) const noexcept {
        return cyskalyr::inverseRotate(rotation, p - position);
    }

    [[nodiscard]] cyskalyr::Vec3 transformDir(const cyskalyr::Vec3& d) const noexcept {
        return cyskalyr::rotate(rotation, d);
    }

    [[nodiscard]] cyskalyr::Vec3 inverseTransformDir(const cyskalyr::Vec3& d) const noexcept {
        return cyskalyr::inverseRotate(rotation, d);
    }

    /// The rotation of the product is renormalised (unit quaternion, or the identity below 1e-6).
    [[nodiscard]] Transform operator*(const Transform& rhs) const noexcept {
        return {
            position + cyskalyr::rotate(rotation, rhs.position),
            cyskalyr::normalizeOr(rotation * rhs.rotation, cyskalyr::Quat::identity(), 1e-6f),
        };
    }

    [[nodiscard]] Transform inverse() const noexcept {
        const cyskalyr::Quat invR = cyskalyr::conjugate(rotation);
        return {cyskalyr::rotate(invR, -position), invR};
    }
};

/// Bounds of `box` (in the frame of `tf`) in the parent frame: tight for a box.
[[nodiscard]] inline cyskalyr::Aabb transformed(const Transform& tf, const cyskalyr::Aabb& box) noexcept {
    return cyskalyr::transformed(cyskalyr::Transform(tf.position, tf.rotation), box);
}

/// Rigid pose in the world: position in f64 (cm), rotation in f32.
struct WorldTransform {
    cyskalyr::DVec3 position{};
    cyskalyr::Quat rotation{};

    [[nodiscard]] static constexpr WorldTransform identity() noexcept {
        return {cyskalyr::DVec3::zero(), cyskalyr::Quat::identity()};
    }

    /// Rotated in f32, offset in f64 (cyskalyr::toWorld).
    [[nodiscard]] cyskalyr::DVec3 transformPoint(const cyskalyr::Vec3& localPoint) const noexcept {
        return cyskalyr::toWorld(cyskalyr::rotate(rotation, localPoint), position);
    }

    /// The whole computation in f64, with the f32 rotation.
    [[nodiscard]] cyskalyr::DVec3 transformPoint(const cyskalyr::DVec3& localPoint) const noexcept {
        const cyskalyr::DMat3 m(cyskalyr::Mat3::fromQuat(rotation));
        return position + m * localPoint;
    }

    [[nodiscard]] cyskalyr::Vec3 inverseTransformPointFloat(const cyskalyr::DVec3& worldPoint) const noexcept {
        return cyskalyr::inverseRotate(rotation, cyskalyr::toCameraRelative(worldPoint, position));
    }

    [[nodiscard]] cyskalyr::DVec3 inverseTransformPointDouble(const cyskalyr::DVec3& worldPoint) const noexcept {
        const cyskalyr::DMat3 m(cyskalyr::transpose(cyskalyr::Mat3::fromQuat(rotation)));
        return m * (worldPoint - position);
    }

    /// Conservative world bounds: the local box rotated in f32, then placed in f64.
    [[nodiscard]] cyskalyr::DAabb transformAabb(const cyskalyr::Aabb& localBounds) const noexcept {
        const cyskalyr::Aabb rotated =
            cyskalyr::transformed(cyskalyr::Transform(cyskalyr::Vec3::zero(), rotation), localBounds);
        return cyskalyr::DAabb{cyskalyr::toWorld(rotated.lower, position), cyskalyr::toWorld(rotated.upper, position)};
    }
};

/// Island-local float32 simulation frame centered at a double3 world origin.
/// Enables 100% float32 SIMD narrow-phase & TGS solving with sub-mm accuracy even at 10^8 km.
struct IslandFrame {
    cyskalyr::DVec3 origin{};

    [[nodiscard]] cyskalyr::Vec3 toLocal(const cyskalyr::DVec3& worldPos) const noexcept {
        return cyskalyr::toCameraRelative(worldPos, origin);
    }

    [[nodiscard]] Transform toLocal(const WorldTransform& tf) const noexcept {
        return Transform{toLocal(tf.position), tf.rotation};
    }

    [[nodiscard]] cyskalyr::DVec3 toWorld(const cyskalyr::Vec3& localPos) const noexcept {
        return cyskalyr::toWorld(localPos, origin);
    }

    [[nodiscard]] WorldTransform toWorld(const Transform& localTf) const noexcept {
        return WorldTransform{toWorld(localTf.position), localTf.rotation};
    }
};

} // namespace cyphys

#include "cyphys/core/FpStrictEnd.h"
