#pragma once

#include "cyphys/math/DeterminismMath.h"

#include <array>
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
    [[nodiscard]] Vec3 operator/(float s) const noexcept {
        const float inv = math::safeDiv(1.0f, s, 0.0f);
        return {x * inv, y * inv, z * inv};
    }

    constexpr Vec3& operator+=(const Vec3& r) noexcept { x += r.x; y += r.y; z += r.z; return *this; }
    constexpr Vec3& operator-=(const Vec3& r) noexcept { x -= r.x; y -= r.y; z -= r.z; return *this; }
    constexpr Vec3& operator*=(float s) noexcept { x *= s; y *= s; z *= s; return *this; }

    [[nodiscard]] constexpr bool operator==(const Vec3& r) const noexcept = default;

    [[nodiscard]] constexpr float dot(const Vec3& r) const noexcept {
        return (x * r.x + y * r.y) + z * r.z;
    }

    [[nodiscard]] constexpr Vec3 cross(const Vec3& r) const noexcept {
        return {
            y * r.z - z * r.y,
            z * r.x - x * r.z,
            x * r.y - y * r.x,
        };
    }

    [[nodiscard]] constexpr float lengthSq() const noexcept {
        return dot(*this);
    }

    [[nodiscard]] float length() const noexcept {
        return math::safeSqrt(lengthSq());
    }

    [[nodiscard]] Vec3 normalized(const Vec3& fallback = Vec3::zero()) const noexcept {
        const float lSq = lengthSq();
        if (lSq <= math::kSmallEpsilon) {
            return fallback;
        }
        const float invL = 1.0f / std::sqrt(lSq);
        return {x * invL, y * invL, z * invL};
    }

    [[nodiscard]] bool isFinite() const noexcept {
        return math::isFinite(x) && math::isFinite(y) && math::isFinite(z);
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
    return {math::min(a.x, b.x), math::min(a.y, b.y), math::min(a.z, b.z)};
}

[[nodiscard]] inline Vec3 maxVec(const Vec3& a, const Vec3& b) noexcept {
    return {math::max(a.x, b.x), math::max(a.y, b.y), math::max(a.z, b.z)};
}

[[nodiscard]] inline Vec3 absVec(const Vec3& v) noexcept {
    return {math::abs(v.x), math::abs(v.y), math::abs(v.z)};
}

[[nodiscard]] inline Vec3 clampVec(const Vec3& v, const Vec3& lo, const Vec3& hi) noexcept {
    return {math::clamp(v.x, lo.x, hi.x), math::clamp(v.y, lo.y, hi.y), math::clamp(v.z, lo.z, hi.z)};
}

/// Computes an arbitrary deterministic orthonormal basis (t1, t2) orthogonal to unit vector n.
inline void computeOrthonormalBasis(const Vec3& n, Vec3& t1, Vec3& t2) noexcept {
    if (math::abs(n.x) >= 0.57735f) {
        t1 = Vec3{n.y, -n.x, 0.0f}.normalized(Vec3::unitX());
    } else {
        t1 = Vec3{0.0f, n.z, -n.y}.normalized(Vec3::unitY());
    }
    t2 = n.cross(t1).normalized(Vec3::unitZ());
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

    [[nodiscard]] constexpr double dot(const Vec3d& r) const noexcept {
        return (x * r.x + y * r.y) + z * r.z;
    }

    [[nodiscard]] constexpr Vec3d cross(const Vec3d& r) const noexcept {
        return {
            y * r.z - z * r.y,
            z * r.x - x * r.z,
            x * r.y - y * r.x,
        };
    }

    [[nodiscard]] constexpr double lengthSq() const noexcept { return dot(*this); }
    [[nodiscard]] double length() const noexcept { return math::safeSqrt(lengthSq()); }

    [[nodiscard]] Vec3d normalized(const Vec3d& fallback = Vec3d::zero()) const noexcept {
        const double lSq = lengthSq();
        if (lSq <= 1e-24) {
            return fallback;
        }
        const double invL = 1.0 / std::sqrt(lSq);
        return {x * invL, y * invL, z * invL};
    }

    [[nodiscard]] constexpr Vec3 toFloat() const noexcept {
        return {static_cast<float>(x), static_cast<float>(y), static_cast<float>(z)};
    }

    [[nodiscard]] bool isFinite() const noexcept {
        return math::isFinite(x) && math::isFinite(y) && math::isFinite(z);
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

    [[nodiscard]] constexpr Mat3 transposed() const noexcept {
        return Mat3{row(0), row(1), row(2)};
    }

    [[nodiscard]] constexpr Vec3 operator*(const Vec3& v) const noexcept {
        return {
            (c0.x * v.x + c1.x * v.y) + c2.x * v.z,
            (c0.y * v.x + c1.y * v.y) + c2.y * v.z,
            (c0.z * v.x + c1.z * v.y) + c2.z * v.z,
        };
    }

    [[nodiscard]] constexpr Mat3 operator*(const Mat3& r) const noexcept {
        return Mat3{(*this) * r.c0, (*this) * r.c1, (*this) * r.c2};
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
        return c0.dot(c1.cross(c2));
    }

    /// Inverse computed in double precision with a scale-relative singularity test, so that tiny but
    /// well-conditioned matrices (e.g. the inertia tensor of a 1 cm pebble) are inverted correctly.
    /// Returns zero for singular or non-finite input.
    [[nodiscard]] Mat3 inverse() const noexcept {
        const double a00 = c0.x, a10 = c0.y, a20 = c0.z;
        const double a01 = c1.x, a11 = c1.y, a21 = c1.z;
        const double a02 = c2.x, a12 = c2.y, a22 = c2.z;
        const double elems[9] = {a00, a10, a20, a01, a11, a21, a02, a12, a22};
        double scale = 0.0;
        for (double e : elems) {
            const double ae = e < 0.0 ? -e : e;
            if (!(ae <= 1.0e300)) return Mat3::zero(); // NaN / inf
            scale = ae > scale ? ae : scale;
        }
        if (scale == 0.0) return Mat3::zero();
        // Adjugate (row-major inverse = adj / det).
        const double i00 = a11 * a22 - a12 * a21;
        const double i01 = a02 * a21 - a01 * a22;
        const double i02 = a01 * a12 - a02 * a11;
        const double i10 = a12 * a20 - a10 * a22;
        const double i11 = a00 * a22 - a02 * a20;
        const double i12 = a02 * a10 - a00 * a12;
        const double i20 = a10 * a21 - a11 * a20;
        const double i21 = a01 * a20 - a00 * a21;
        const double i22 = a00 * a11 - a01 * a10;
        const double det = a00 * i00 + a01 * i10 + a02 * i20;
        const double detAbs = det < 0.0 ? -det : det;
        if (!(detAbs > 1.0e-10 * scale * scale * scale)) {
            return Mat3::zero();
        }
        const double invDet = 1.0 / det;
        return Mat3{
            Vec3{static_cast<float>(i00 * invDet), static_cast<float>(i10 * invDet), static_cast<float>(i20 * invDet)},
            Vec3{static_cast<float>(i01 * invDet), static_cast<float>(i11 * invDet), static_cast<float>(i21 * invDet)},
            Vec3{static_cast<float>(i02 * invDet), static_cast<float>(i12 * invDet), static_cast<float>(i22 * invDet)},
        };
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
        return {
            (c0.x * p.x + c1.x * p.y) + (c2.x * p.z + c3.x),
            (c0.y * p.x + c1.y * p.y) + (c2.y * p.z + c3.y),
            (c0.z * p.x + c1.z * p.y) + (c2.z * p.z + c3.z),
        };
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

    [[nodiscard]] static InertiaTensor capsuleY(float mass, float radius, float halfHeight) noexcept {
        // Capsule along Y axis: cylinder of height 2*halfHeight + 2 hemispheres of radius r.
        const float r2 = radius * radius;
        const float h = 2.0f * halfHeight;
        const float vCyl = math::kPi * r2 * h;
        const float vSph = (4.0f / 3.0f) * math::kPi * r2 * radius;
        const float vTot = vCyl + vSph;
        if (vTot <= math::kSmallEpsilon) {
            return sphere(mass, math::max(radius, 0.01f));
        }
        const float mCyl = mass * (vCyl / vTot);
        const float mSph = mass * (vSph / vTot);
        const float iy = mCyl * 0.5f * r2 + mSph * 0.4f * r2;
        const float ix = mCyl * (h * h / 12.0f + 0.25f * r2)
                       + mSph * (0.4f * r2 + halfHeight * halfHeight + 0.75f * radius * halfHeight);
        return fromDiagonal({ix, iy, ix});
    }

    [[nodiscard]] static InertiaTensor cylinderY(float mass, float radius, float halfHeight) noexcept {
        const float r2 = radius * radius;
        const float h = 2.0f * halfHeight;
        const float iy = 0.5f * mass * r2;
        const float ix = mass * (3.0f * r2 + h * h) / 12.0f;
        return fromDiagonal({ix, iy, ix});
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
