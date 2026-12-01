#pragma once

#include "cyphys/math/Vectors.h"

#include <cyskalyr/linear/Quat.h>

#include "cyphys/math/FpStrictBegin.h"

namespace cyphys {

struct Quat {
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;
    float w = 1.0f;

    constexpr Quat() noexcept = default;
    constexpr Quat(float x_, float y_, float z_, float w_) noexcept : x(x_), y(y_), z(z_), w(w_) {}

    [[nodiscard]] static constexpr Quat identity() noexcept {
        return {0.0f, 0.0f, 0.0f, 1.0f};
    }

    /// The same quaternion as CySkalyr's type (until the public API uses CySkalyr's types, phase 3).
    [[nodiscard]] constexpr cyskalyr::Quat toSkalyr() const noexcept { return {x, y, z, w}; }
    [[nodiscard]] static constexpr Quat fromSkalyr(const cyskalyr::Quat& q) noexcept { return {q.x, q.y, q.z, q.w}; }

    /// Rotation of `radians` about `axis`, which need not be unit (the +Y axis when it has no direction).
    [[nodiscard]] static Quat fromAxisAngle(const Vec3& axis, float radians) noexcept {
        const Vec3 n = axis.normalized(Vec3::unitY());
        return fromSkalyr(cyskalyr::Quat::fromAxisAngle(n.toSkalyr(), radians));
    }

    [[nodiscard]] static Quat fromEulerXYZ(float rx, float ry, float rz) noexcept {
        const Quat qx = fromAxisAngle(Vec3::unitX(), rx);
        const Quat qy = fromAxisAngle(Vec3::unitY(), ry);
        const Quat qz = fromAxisAngle(Vec3::unitZ(), rz);
        return (qz * qy * qx).normalized();
    }

    [[nodiscard]] static Quat fromMat3(const Mat3& m) noexcept {
        return fromSkalyr(cyskalyr::toQuat(m.toSkalyr())).normalized();
    }

    [[nodiscard]] constexpr float dot(const Quat& r) const noexcept {
        return cyskalyr::dot(toSkalyr(), r.toSkalyr());
    }

    [[nodiscard]] constexpr float lengthSq() const noexcept {
        return cyskalyr::lengthSquared(toSkalyr());
    }

    /// Unit quaternion, or the identity when the length is not above 1e-6 (or is not finite).
    [[nodiscard]] Quat normalized() const noexcept {
        return fromSkalyr(cyskalyr::normalizeOr(toSkalyr(), cyskalyr::Quat::identity(), math::kEpsilon));
    }

    [[nodiscard]] constexpr Quat conjugate() const noexcept {
        return fromSkalyr(cyskalyr::conjugate(toSkalyr()));
    }

    [[nodiscard]] constexpr Quat operator-() const noexcept {
        return fromSkalyr(-toSkalyr());
    }

    [[nodiscard]] constexpr Quat operator*(const Quat& r) const noexcept {
        return fromSkalyr(toSkalyr() * r.toSkalyr());
    }

    [[nodiscard]] constexpr Vec3 rotate(const Vec3& v) const noexcept {
        return Vec3::fromSkalyr(cyskalyr::rotate(toSkalyr(), v.toSkalyr()));
    }

    [[nodiscard]] constexpr Vec3 rotateInv(const Vec3& v) const noexcept {
        return Vec3::fromSkalyr(cyskalyr::inverseRotate(toSkalyr(), v.toSkalyr()));
    }

    [[nodiscard]] Mat3 toMat3() const noexcept {
        return Mat3::fromSkalyr(cyskalyr::Mat3::fromQuat(toSkalyr()));
    }

    /// Integrates angular velocity omega (rad/s, world axes) over dt with the exponential map
    /// (cyskalyr::integrateRotation): exact for a constant velocity, renormalised.
    [[nodiscard]] Quat integrate(const Vec3& omega, float dt) const noexcept {
        return fromSkalyr(cyskalyr::integrateRotation(toSkalyr(), omega.toSkalyr(), dt));
    }

    /// Decomposes this quaternion into q = swing * twist around unit axis twistAxis.
    /// (cyskalyr::swingTwist): the twist keeps the sign of this quaternion; a half turn about an axis
    /// perpendicular to the twist axis has no defined twist (identity twist, swing = this).
    void swingTwistDecomposition(const Vec3& twistAxis, Quat& outSwing, Quat& outTwist) const noexcept {
        const Vec3 axis = twistAxis.normalized(Vec3::unitX());
        const cyskalyr::SwingTwist parts = cyskalyr::swingTwist(toSkalyr(), axis.toSkalyr());
        outSwing = fromSkalyr(parts.swing);
        outTwist = fromSkalyr(parts.twist);
    }

    [[nodiscard]] static Quat slerp(const Quat& a, const Quat& b, float t) noexcept {
        return fromSkalyr(cyskalyr::slerp(a.toSkalyr(), b.toSkalyr(), t));
    }

    [[nodiscard]] bool isFinite() const noexcept {
        return cyskalyr::isFinite(x) && cyskalyr::isFinite(y) && cyskalyr::isFinite(z) && cyskalyr::isFinite(w);
    }
};

struct Transform {
    Vec3 position = Vec3::zero();
    Quat rotation = Quat::identity();

    [[nodiscard]] static constexpr Transform identity() noexcept {
        return {Vec3::zero(), Quat::identity()};
    }

    [[nodiscard]] Vec3 transformPoint(const Vec3& p) const noexcept {
        return position + rotation.rotate(p);
    }

    [[nodiscard]] Vec3 inverseTransformPoint(const Vec3& p) const noexcept {
        return rotation.rotateInv(p - position);
    }

    [[nodiscard]] Vec3 transformDir(const Vec3& d) const noexcept {
        return rotation.rotate(d);
    }

    [[nodiscard]] Vec3 inverseTransformDir(const Vec3& d) const noexcept {
        return rotation.rotateInv(d);
    }

    [[nodiscard]] Transform operator*(const Transform& rhs) const noexcept {
        return {
            position + rotation.rotate(rhs.position),
            (rotation * rhs.rotation).normalized(),
        };
    }

    [[nodiscard]] Transform inverse() const noexcept {
        const Quat invR = rotation.conjugate();
        return {invR.rotate(-position), invR};
    }
};

} // namespace cyphys

#include "cyphys/math/FpStrictEnd.h"
