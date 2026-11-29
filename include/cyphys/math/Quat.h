#pragma once

#include "cyphys/math/Vectors.h"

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

    [[nodiscard]] static Quat fromAxisAngle(const Vec3& axis, float radians) noexcept {
        const Vec3 n = axis.normalized(Vec3::unitY());
        const float half = 0.5f * radians;
        const float s = math::detSin(half);
        const float c = math::detCos(half);
        return Quat{n.x * s, n.y * s, n.z * s, c}.normalized();
    }

    [[nodiscard]] static Quat fromEulerXYZ(float rx, float ry, float rz) noexcept {
        const Quat qx = fromAxisAngle(Vec3::unitX(), rx);
        const Quat qy = fromAxisAngle(Vec3::unitY(), ry);
        const Quat qz = fromAxisAngle(Vec3::unitZ(), rz);
        return (qz * qy * qx).normalized();
    }

    [[nodiscard]] static Quat fromMat3(const Mat3& m) noexcept {
        const float trace = m.c0.x + m.c1.y + m.c2.z;
        Quat q;
        if (trace > 0.0f) {
            const float s = std::sqrt(trace + 1.0f) * 2.0f;
            const float invS = 1.0f / s;
            q.w = 0.25f * s;
            q.x = (m.c1.z - m.c2.y) * invS;
            q.y = (m.c2.x - m.c0.z) * invS;
            q.z = (m.c0.y - m.c1.x) * invS;
        } else if (m.c0.x > m.c1.y && m.c0.x > m.c2.z) {
            const float s = std::sqrt(1.0f + m.c0.x - m.c1.y - m.c2.z) * 2.0f;
            const float invS = 1.0f / s;
            q.w = (m.c1.z - m.c2.y) * invS;
            q.x = 0.25f * s;
            q.y = (m.c0.y + m.c1.x) * invS;
            q.z = (m.c2.x + m.c0.z) * invS;
        } else if (m.c1.y > m.c2.z) {
            const float s = std::sqrt(1.0f + m.c1.y - m.c0.x - m.c2.z) * 2.0f;
            const float invS = 1.0f / s;
            q.w = (m.c2.x - m.c0.z) * invS;
            q.x = (m.c0.y + m.c1.x) * invS;
            q.y = 0.25f * s;
            q.z = (m.c1.z + m.c2.y) * invS;
        } else {
            const float s = std::sqrt(1.0f + m.c2.z - m.c0.x - m.c1.y) * 2.0f;
            const float invS = 1.0f / s;
            q.w = (m.c0.y - m.c1.x) * invS;
            q.x = (m.c2.x + m.c0.z) * invS;
            q.y = (m.c1.z + m.c2.y) * invS;
            q.z = 0.25f * s;
        }
        return q.normalized();
    }

    [[nodiscard]] constexpr float dot(const Quat& r) const noexcept {
        return (x * r.x + y * r.y) + (z * r.z + w * r.w);
    }

    [[nodiscard]] constexpr float lengthSq() const noexcept {
        return dot(*this);
    }

    [[nodiscard]] Quat normalized() const noexcept {
        const float lSq = lengthSq();
        if (lSq <= math::kSmallEpsilon) {
            return Quat::identity();
        }
        const float invL = 1.0f / std::sqrt(lSq);
        return {x * invL, y * invL, z * invL, w * invL};
    }

    [[nodiscard]] constexpr Quat conjugate() const noexcept {
        return {-x, -y, -z, w};
    }

    [[nodiscard]] constexpr Quat operator-() const noexcept {
        return {-x, -y, -z, -w};
    }

    [[nodiscard]] constexpr Quat operator*(const Quat& r) const noexcept {
        return {
            w * r.x + x * r.w + y * r.z - z * r.y,
            w * r.y - x * r.z + y * r.w + z * r.x,
            w * r.z + x * r.y - y * r.x + z * r.w,
            w * r.w - x * r.x - y * r.y - z * r.z,
        };
    }

    [[nodiscard]] constexpr Vec3 rotate(const Vec3& v) const noexcept {
        const Vec3 qv{x, y, z};
        const Vec3 t = 2.0f * qv.cross(v);
        return v + t * w + qv.cross(t);
    }

    [[nodiscard]] constexpr Vec3 rotateInv(const Vec3& v) const noexcept {
        return conjugate().rotate(v);
    }

    [[nodiscard]] Mat3 toMat3() const noexcept {
        const float xx = x * x;
        const float yy = y * y;
        const float zz = z * z;
        const float xy = x * y;
        const float xz = x * z;
        const float yz = y * z;
        const float wx = w * x;
        const float wy = w * y;
        const float wz = w * z;

        return Mat3{
            {1.0f - 2.0f * (yy + zz), 2.0f * (xy + wz), 2.0f * (xz - wy)},
            {2.0f * (xy - wz), 1.0f - 2.0f * (xx + zz), 2.0f * (yz + wx)},
            {2.0f * (xz + wy), 2.0f * (yz - wx), 1.0f - 2.0f * (xx + yy)},
        };
    }

    /// Integrates angular velocity omega (rad/s) over dt using exponential map.
    [[nodiscard]] Quat integrate(const Vec3& omega, float dt) const noexcept {
        const float angle = omega.length() * dt;
        if (angle <= math::kSmallEpsilon) {
            return *this;
        }
        const Vec3 axis = omega * (dt / angle);
        const Quat dq = Quat::fromAxisAngle(axis, angle);
        return (dq * (*this)).normalized();
    }

    /// Decomposes this quaternion into q = swing * twist around unit axis twistAxis.
    void swingTwistDecomposition(const Vec3& twistAxis, Quat& outSwing, Quat& outTwist) const noexcept {
        const Vec3 axis = twistAxis.normalized(Vec3::unitX());
        const Vec3 ra{x, y, z};
        const Vec3 proj = axis * ra.dot(axis);
        Quat twist{proj.x, proj.y, proj.z, w};
        if (twist.lengthSq() <= math::kSmallEpsilon) {
            outTwist = Quat::identity();
            outSwing = *this;
            return;
        }
        outTwist = twist.normalized();
        outSwing = ((*this) * outTwist.conjugate()).normalized();
    }

    [[nodiscard]] static Quat slerp(const Quat& a, const Quat& b, float t) noexcept {
        float cosTheta = a.dot(b);
        Quat bAdj = b;
        if (cosTheta < 0.0f) {
            cosTheta = -cosTheta;
            bAdj = -b;
        }
        if (cosTheta > 0.9995f) {
            return Quat{
                a.x + (bAdj.x - a.x) * t,
                a.y + (bAdj.y - a.y) * t,
                a.z + (bAdj.z - a.z) * t,
                a.w + (bAdj.w - a.w) * t,
            }.normalized();
        }
        const float theta = math::safeAcos(cosTheta);
        const float sinTheta = math::detSin(theta);
        const float s0 = math::detSin((1.0f - t) * theta) / sinTheta;
        const float s1 = math::detSin(t * theta) / sinTheta;
        return Quat{
            a.x * s0 + bAdj.x * s1,
            a.y * s0 + bAdj.y * s1,
            a.z * s0 + bAdj.z * s1,
            a.w * s0 + bAdj.w * s1,
        }.normalized();
    }

    [[nodiscard]] bool isFinite() const noexcept {
        return math::isFinite(x) && math::isFinite(y) && math::isFinite(z) && math::isFinite(w);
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
