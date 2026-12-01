#pragma once

#include "cyphys/math/DeterminismMath.h"
#include "cyphys/core/Units.h"

#include <cyskalyr/linear/Mat3.h>
#include <cyskalyr/linear/Mat4.h>
#include <cyskalyr/linear/Vec3.h>

#include <array>
#include <initializer_list>
#include <cstdint>

#include "cyphys/math/FpStrictBegin.h"

namespace cyphys {

struct Vec3 {
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;

    constexpr Vec3() noexcept = default;
    constexpr Vec3(float x_, float y_, float z_) noexcept : x(x_), y(y_), z(z_) {}
    explicit constexpr Vec3(float s) noexcept : x(s), y(s), z(s) {}

    [[nodiscard]] static constexpr Vec3 zero() noexcept { return {0.0f, 0.0f, 0.0f}; }
    [[nodiscard]] static constexpr Vec3 one() noexcept { return {1.0f, 1.0f, 1.0f}; }
    [[nodiscard]] static constexpr Vec3 unitX() noexcept { return {1.0f, 0.0f, 0.0f}; }
    [[nodiscard]] static constexpr Vec3 unitY() noexcept { return {0.0f, 1.0f, 0.0f}; }
    [[nodiscard]] static constexpr Vec3 unitZ() noexcept { return {0.0f, 0.0f, 1.0f}; }

    [[nodiscard]] constexpr float operator[](int i) const noexcept {
        return (i == 0) ? x : ((i == 1) ? y : z);
    }

    [[nodiscard]] constexpr float& operator[](int i) noexcept {
        return (i == 0) ? x : ((i == 1) ? y : z);
    }

    [[nodiscard]] constexpr Vec3 operator-() const noexcept { return {-x, -y, -z}; }
    [[nodiscard]] constexpr Vec3 operator+(const Vec3& r) const noexcept { return {x + r.x, y + r.y, z + r.z}; }
    [[nodiscard]] constexpr Vec3 operator-(const Vec3& r) const noexcept { return {x - r.x, y - r.y, z - r.z}; }
    [[nodiscard]] constexpr Vec3 operator*(float s) const noexcept { return {x * s, y * s, z * s}; }
    [[nodiscard]] constexpr Vec3 operator*(const Vec3& r) const noexcept { return {x * r.x, y * r.y, z * r.z}; }
    /// Division by s; the zero vector when |s| <= 1e-12.
    [[nodiscard]] Vec3 operator/(float s) const noexcept {
        if (math::abs(s) <= math::kSmallEpsilon) return Vec3::zero();
        return fromSkalyr(toSkalyr() / s);
    }

    constexpr Vec3& operator+=(const Vec3& r) noexcept { x += r.x; y += r.y; z += r.z; return *this; }
    constexpr Vec3& operator-=(const Vec3& r) noexcept { x -= r.x; y -= r.y; z -= r.z; return *this; }
    constexpr Vec3& operator*=(float s) noexcept { x *= s; y *= s; z *= s; return *this; }

    [[nodiscard]] constexpr bool operator==(const Vec3& r) const noexcept = default;

    /// The same vector as CySkalyr's type (until the public API uses CySkalyr's types, phase 3).
    [[nodiscard]] constexpr cyskalyr::Vec3 toSkalyr() const noexcept { return {x, y, z}; }
    [[nodiscard]] static constexpr Vec3 fromSkalyr(const cyskalyr::Vec3& v) noexcept { return {v.x, v.y, v.z}; }

    [[nodiscard]] constexpr float dot(const Vec3& r) const noexcept {
        return cyskalyr::dot(toSkalyr(), r.toSkalyr());
    }

    [[nodiscard]] constexpr Vec3 cross(const Vec3& r) const noexcept {
        return fromSkalyr(cyskalyr::cross(toSkalyr(), r.toSkalyr()));
    }

    [[nodiscard]] constexpr float lengthSq() const noexcept {
        return cyskalyr::lengthSquared(toSkalyr());
    }

    [[nodiscard]] float length() const noexcept {
        return cyskalyr::length(toSkalyr());
    }

    /// Unit vector, or `fallback` when the length is not above 1e-6 (or is not finite).
    [[nodiscard]] Vec3 normalized(const Vec3& fallback = Vec3::zero()) const noexcept {
        return fromSkalyr(cyskalyr::normalizeOr(toSkalyr(), fallback.toSkalyr(), math::kEpsilon));
    }

    [[nodiscard]] bool isFinite() const noexcept {
        return cyskalyr::isFinite(x) && cyskalyr::isFinite(y) && cyskalyr::isFinite(z);
    }
};

[[nodiscard]] inline constexpr Vec3 operator*(float s, const Vec3& v) noexcept {
    return v * s;
}

[[nodiscard]] inline float dot(const Vec3& a, const Vec3& b) noexcept {
    return a.dot(b);
}

[[nodiscard]] inline Vec3 cross(const Vec3& a, const Vec3& b) noexcept {
    return a.cross(b);
}

[[nodiscard]] inline Vec3 minVec(const Vec3& a, const Vec3& b) noexcept {
    return Vec3::fromSkalyr((cyskalyr::min)(a.toSkalyr(), b.toSkalyr()));
}

[[nodiscard]] inline Vec3 maxVec(const Vec3& a, const Vec3& b) noexcept {
    return Vec3::fromSkalyr((cyskalyr::max)(a.toSkalyr(), b.toSkalyr()));
}

[[nodiscard]] inline Vec3 absVec(const Vec3& v) noexcept {
    return Vec3::fromSkalyr(cyskalyr::abs(v.toSkalyr()));
}

[[nodiscard]] inline Vec3 clampVec(const Vec3& v, const Vec3& lo, const Vec3& hi) noexcept {
    return {math::clamp(v.x, lo.x, hi.x), math::clamp(v.y, lo.y, hi.y), math::clamp(v.z, lo.z, hi.z)};
}

/// Deterministic orthonormal basis (t1, t2) orthogonal to unit vector n, cross(t1, t2) == n
/// (cyskalyr::stableOrthonormalBasis: continuous except across |n.x| == 1 / sqrt(3)).
inline void computeOrthonormalBasis(const Vec3& n, Vec3& t1, Vec3& t2) noexcept {
    const cyskalyr::OrthonormalBasis basis = cyskalyr::stableOrthonormalBasis(n.toSkalyr());
    t1 = Vec3::fromSkalyr(basis.tangent);
    t2 = Vec3::fromSkalyr(basis.bitangent);
}

struct Vec3d {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    constexpr Vec3d() noexcept = default;
    constexpr Vec3d(double x_, double y_, double z_) noexcept : x(x_), y(y_), z(z_) {}
    explicit constexpr Vec3d(const Vec3& v) noexcept : x(v.x), y(v.y), z(v.z) {}

    [[nodiscard]] static constexpr Vec3d zero() noexcept { return {0.0, 0.0, 0.0}; }

    [[nodiscard]] constexpr double operator[](int i) const noexcept {
        return (i == 0) ? x : ((i == 1) ? y : z);
    }

    [[nodiscard]] constexpr double& operator[](int i) noexcept {
        return (i == 0) ? x : ((i == 1) ? y : z);
    }

    [[nodiscard]] constexpr Vec3d operator-() const noexcept { return {-x, -y, -z}; }
    [[nodiscard]] constexpr Vec3d operator+(const Vec3d& r) const noexcept { return {x + r.x, y + r.y, z + r.z}; }
    [[nodiscard]] constexpr Vec3d operator-(const Vec3d& r) const noexcept { return {x - r.x, y - r.y, z - r.z}; }
    [[nodiscard]] constexpr Vec3d operator*(double s) const noexcept { return {x * s, y * s, z * s}; }

    constexpr Vec3d& operator+=(const Vec3d& r) noexcept { x += r.x; y += r.y; z += r.z; return *this; }
    constexpr Vec3d& operator-=(const Vec3d& r) noexcept { x -= r.x; y -= r.y; z -= r.z; return *this; }
    constexpr Vec3d& operator*=(double s) noexcept { x *= s; y *= s; z *= s; return *this; }

    [[nodiscard]] constexpr bool operator==(const Vec3d& r) const noexcept = default;

    /// The same vector as CySkalyr's type (until the public API uses CySkalyr's types, phase 3).
    [[nodiscard]] constexpr cyskalyr::DVec3 toSkalyr() const noexcept { return {x, y, z}; }
    [[nodiscard]] static constexpr Vec3d fromSkalyr(const cyskalyr::DVec3& v) noexcept { return {v.x, v.y, v.z}; }

    [[nodiscard]] constexpr double dot(const Vec3d& r) const noexcept { return cyskalyr::dot(toSkalyr(), r.toSkalyr()); }

    [[nodiscard]] constexpr Vec3d cross(const Vec3d& r) const noexcept {
        return fromSkalyr(cyskalyr::cross(toSkalyr(), r.toSkalyr()));
    }

    [[nodiscard]] constexpr double lengthSq() const noexcept { return cyskalyr::lengthSquared(toSkalyr()); }
    [[nodiscard]] double length() const noexcept { return cyskalyr::length(toSkalyr()); }

    /// Unit vector, or `fallback` when the length is not above 1e-12 (or is not finite).
    [[nodiscard]] Vec3d normalized(const Vec3d& fallback = Vec3d::zero()) const noexcept {
        return fromSkalyr(cyskalyr::normalizeOr(toSkalyr(), fallback.toSkalyr(), 1e-12));
    }

    [[nodiscard]] constexpr Vec3 toFloat() const noexcept {
        return Vec3::fromSkalyr(cyskalyr::Vec3(toSkalyr()));
    }

    [[nodiscard]] bool isFinite() const noexcept {
        return cyskalyr::isFinite(x) && cyskalyr::isFinite(y) && cyskalyr::isFinite(z);
    }
};

[[nodiscard]] inline constexpr Vec3d operator*(double s, const Vec3d& v) noexcept {
    return v * s;
}

struct Vec4 {
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;
    float w = 0.0f;

    constexpr Vec4() noexcept = default;
    constexpr Vec4(float x_, float y_, float z_, float w_) noexcept : x(x_), y(y_), z(z_), w(w_) {}
    constexpr Vec4(const Vec3& v, float w_) noexcept : x(v.x), y(v.y), z(v.z), w(w_) {}

    [[nodiscard]] constexpr Vec3 xyz() const noexcept { return {x, y, z}; }
    [[nodiscard]] constexpr float dot(const Vec4& r) const noexcept {
        return (x * r.x + y * r.y) + (z * r.z + w * r.w);
    }
};

/// Column-major 3x3 matrix (c0, c1, c2 are columns).
struct Mat3 {
    Vec3 c0{1.0f, 0.0f, 0.0f};
    Vec3 c1{0.0f, 1.0f, 0.0f};
    Vec3 c2{0.0f, 0.0f, 1.0f};

    constexpr Mat3() noexcept = default;
    constexpr Mat3(const Vec3& col0, const Vec3& col1, const Vec3& col2) noexcept
        : c0(col0), c1(col1), c2(col2) {}

    [[nodiscard]] static constexpr Mat3 identity() noexcept {
        return Mat3{{1.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 1.0f}};
    }

    [[nodiscard]] static constexpr Mat3 zero() noexcept {
        return Mat3{Vec3::zero(), Vec3::zero(), Vec3::zero()};
    }

    [[nodiscard]] static constexpr Mat3 diagonal(const Vec3& d) noexcept {
        return Mat3{{d.x, 0.0f, 0.0f}, {0.0f, d.y, 0.0f}, {0.0f, 0.0f, d.z}};
    }

    [[nodiscard]] static constexpr Mat3 skew(const Vec3& v) noexcept {
        return Mat3{
            {0.0f, v.z, -v.y},
            {-v.z, 0.0f, v.x},
            {v.y, -v.x, 0.0f},
        };
    }

    [[nodiscard]] constexpr Vec3 column(int i) const noexcept {
        return (i == 0) ? c0 : ((i == 1) ? c1 : c2);
    }

    [[nodiscard]] constexpr Vec3 row(int i) const noexcept {
        return {c0[i], c1[i], c2[i]};
    }

    /// The same matrix as CySkalyr's type (until the public API uses CySkalyr's types, phase 3).
    [[nodiscard]] constexpr cyskalyr::Mat3 toSkalyr() const noexcept {
        return {c0.toSkalyr(), c1.toSkalyr(), c2.toSkalyr()};
    }
    [[nodiscard]] static constexpr Mat3 fromSkalyr(const cyskalyr::Mat3& m) noexcept {
        return {Vec3::fromSkalyr(m.c0), Vec3::fromSkalyr(m.c1), Vec3::fromSkalyr(m.c2)};
    }

    [[nodiscard]] constexpr Mat3 transposed() const noexcept {
        return fromSkalyr(cyskalyr::transpose(toSkalyr()));
    }

    [[nodiscard]] constexpr Vec3 operator*(const Vec3& v) const noexcept {
        return Vec3::fromSkalyr(toSkalyr() * v.toSkalyr());
    }

    [[nodiscard]] constexpr Mat3 operator*(const Mat3& r) const noexcept {
        return fromSkalyr(toSkalyr() * r.toSkalyr());
    }

    [[nodiscard]] constexpr Mat3 operator+(const Mat3& r) const noexcept {
        return Mat3{c0 + r.c0, c1 + r.c1, c2 + r.c2};
    }

    [[nodiscard]] constexpr Mat3 operator-(const Mat3& r) const noexcept {
        return Mat3{c0 - r.c0, c1 - r.c1, c2 - r.c2};
    }

    [[nodiscard]] constexpr Mat3 operator*(float s) const noexcept {
        return Mat3{c0 * s, c1 * s, c2 * s};
    }

    [[nodiscard]] constexpr float determinant() const noexcept {
        return cyskalyr::determinant(toSkalyr());
    }

    /// Inverse computed in double precision with a scale-relative singularity test, so that tiny but
    /// well-conditioned matrices (e.g. the inertia tensor of a 1 cm pebble) are inverted correctly.
    /// Returns zero for singular or non-finite input.
    [[nodiscard]] Mat3 inverse() const noexcept {
        const cyskalyr::DMat3 m(toSkalyr());
        double scale = 0.0;
        for (const cyskalyr::DVec3& column : {m.c0, m.c1, m.c2}) {
            for (const double e : {column.x, column.y, column.z}) {
                const double ae = cyskalyr::abs(e);
                if (!(ae <= 1.0e300)) return Mat3::zero(); // NaN / inf
                scale = (cyskalyr::max)(ae, scale);
            }
        }
        if (scale == 0.0) return Mat3::zero();
        if (!(cyskalyr::abs(cyskalyr::determinant(m)) > 1.0e-10 * scale * scale * scale)) {
            return Mat3::zero();
        }
        return fromSkalyr(cyskalyr::Mat3(cyskalyr::inverse(m)));
    }

    [[nodiscard]] bool isFinite() const noexcept {
        return c0.isFinite() && c1.isFinite() && c2.isFinite();
    }
};

struct Mat4 {
    Vec4 c0{1.0f, 0.0f, 0.0f, 0.0f};
    Vec4 c1{0.0f, 1.0f, 0.0f, 0.0f};
    Vec4 c2{0.0f, 0.0f, 1.0f, 0.0f};
    Vec4 c3{0.0f, 0.0f, 0.0f, 1.0f};

    [[nodiscard]] static constexpr Mat4 identity() noexcept { return Mat4{}; }

    [[nodiscard]] constexpr Vec3 transformPoint(const Vec3& p) const noexcept {
        const cyskalyr::Mat4 m{{c0.x, c0.y, c0.z, c0.w}, {c1.x, c1.y, c1.z, c1.w}, {c2.x, c2.y, c2.z, c2.w},
                               {c3.x, c3.y, c3.z, c3.w}};
        return Vec3::fromSkalyr(cyskalyr::transformPoint(m, p.toSkalyr()));
    }
};

/// Symmetric 3x3 inertia tensor (stored as Mat3 + helper factories for primitives).
struct InertiaTensor {
    Mat3 matrix = Mat3::identity();

    [[nodiscard]] static InertiaTensor zero() noexcept {
        return InertiaTensor{Mat3::zero()};
    }

    [[nodiscard]] static InertiaTensor fromDiagonal(const Vec3& diag) noexcept {
        return InertiaTensor{Mat3::diagonal(diag)};
    }

    [[nodiscard]] static InertiaTensor sphere(float mass, float radius) noexcept {
        const float i = 0.4f * mass * radius * radius;
        return fromDiagonal({i, i, i});
    }

    [[nodiscard]] static InertiaTensor box(float mass, const Vec3& halfExtents) noexcept {
        const float sx = 2.0f * halfExtents.x;
        const float sy = 2.0f * halfExtents.y;
        const float sz = 2.0f * halfExtents.z;
        const float c = mass / 12.0f;
        return fromDiagonal({
            c * (sy * sy + sz * sz),
            c * (sx * sx + sz * sz),
            c * (sx * sx + sy * sy),
        });
    }

    /// Capsule along the Z axis (up): cylinder of height 2*halfHeight + 2 hemispheres of radius r (cm, kg.cm^2).
    [[nodiscard]] static InertiaTensor capsuleZ(float mass, float radius, float halfHeight) noexcept {
        const float r2 = radius * radius;
        const float h = 2.0f * halfHeight;
        const float vCyl = math::kPi * r2 * h;
        const float vSph = (4.0f / 3.0f) * math::kPi * r2 * radius;
        const float vTot = vCyl + vSph;
        if (vTot <= 1e-6f) { // cm^3
            return sphere(mass, math::max(radius, 1.0f));
        }
        const float mCyl = mass * (vCyl / vTot);
        const float mSph = mass * (vSph / vTot);
        const float iz = mCyl * 0.5f * r2 + mSph * 0.4f * r2;
        const float ix = mCyl * (h * h / 12.0f + 0.25f * r2)
                       + mSph * (0.4f * r2 + halfHeight * halfHeight + 0.75f * radius * halfHeight);
        return fromDiagonal({ix, ix, iz});
    }

    /// Cylinder along the Z axis (up), cm and kg.cm^2.
    [[nodiscard]] static InertiaTensor cylinderZ(float mass, float radius, float halfHeight) noexcept {
        const float r2 = radius * radius;
        const float h = 2.0f * halfHeight;
        const float iz = 0.5f * mass * r2;
        const float ix = mass * (3.0f * r2 + h * h) / 12.0f;
        return fromDiagonal({ix, ix, iz});
    }

    [[nodiscard]] Mat3 inverse() const noexcept {
        return matrix.inverse();
    }

    /// World-space inverse inertia tensor given rotation matrix R and local inverse inertia I_inv.
    [[nodiscard]] static Mat3 rotateInvInertia(const Mat3& rot, const Mat3& localInvInertia) noexcept {
        return rot * localInvInertia * rot.transposed();
    }
};

} // namespace cyphys

#include "cyphys/math/FpStrictEnd.h"
