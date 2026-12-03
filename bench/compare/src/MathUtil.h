// Small double-precision helpers used by the scene generators, the metrics and the backends
// (independent of CySkalyr and of Jolt's maths, so every backend reads the scene the same way).
#pragma once

#include "Scene.h"

#include <cmath>

namespace cmp {

struct Q {
    double x = 0.0, y = 0.0, z = 0.0, w = 1.0;
};

[[nodiscard]] inline Vec3d add(const Vec3d& a, const Vec3d& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
[[nodiscard]] inline Vec3d sub(const Vec3d& a, const Vec3d& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
[[nodiscard]] inline Vec3d mul(const Vec3d& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
[[nodiscard]] inline double dot(const Vec3d& a, const Vec3d& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
[[nodiscard]] inline Vec3d cross(const Vec3d& a, const Vec3d& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
[[nodiscard]] inline double length(const Vec3d& a) { return std::sqrt(dot(a, a)); }
[[nodiscard]] inline Vec3d toD(const Vec3f& v) { return {v.x, v.y, v.z}; }
[[nodiscard]] inline Vec3f toF(const Vec3d& v) {
    return {static_cast<float>(v.x), static_cast<float>(v.y), static_cast<float>(v.z)};
}

[[nodiscard]] inline Q toQ(const Quatf& q) { return {q.x, q.y, q.z, q.w}; }
[[nodiscard]] inline Quatf toQf(const Q& q) {
    return {static_cast<float>(q.x), static_cast<float>(q.y), static_cast<float>(q.z), static_cast<float>(q.w)};
}

/// a * b applies b first, then a (Hamilton product).
[[nodiscard]] inline Q qmul(const Q& a, const Q& b) {
    return {a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
            a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
            a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
            a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z};
}
[[nodiscard]] inline Q qconj(const Q& q) { return {-q.x, -q.y, -q.z, q.w}; }
[[nodiscard]] inline Q qnormalize(const Q& q) {
    const double l = std::sqrt(q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w);
    return l > 0.0 ? Q{q.x / l, q.y / l, q.z / l, q.w / l} : Q{};
}
[[nodiscard]] inline Q qaxisAngle(const Vec3d& axis, double angle) {
    const double l = length(axis);
    const double s = std::sin(0.5 * angle) / (l > 0.0 ? l : 1.0);
    return {axis.x * s, axis.y * s, axis.z * s, std::cos(0.5 * angle)};
}
[[nodiscard]] inline Vec3d qrotate(const Q& q, const Vec3d& v) {
    const Vec3d u{q.x, q.y, q.z};
    const Vec3d t = mul(cross(u, v), 2.0);
    return add(add(v, mul(t, q.w)), cross(u, t));
}

/// Rotation whose local X, Y, Z axes are x, y and cross(x, y) (x and y unit and orthogonal).
[[nodiscard]] inline Q qfromBasis(const Vec3d& x, const Vec3d& y) {
    const Vec3d z = cross(x, y);
    // Columns x, y, z of the rotation matrix.
    const double m00 = x.x, m10 = x.y, m20 = x.z;
    const double m01 = y.x, m11 = y.y, m21 = y.z;
    const double m02 = z.x, m12 = z.y, m22 = z.z;
    const double tr = m00 + m11 + m22;
    Q q;
    if (tr > 0.0) {
        const double s = std::sqrt(tr + 1.0) * 2.0;
        q = {(m21 - m12) / s, (m02 - m20) / s, (m10 - m01) / s, 0.25 * s};
    } else if (m00 > m11 && m00 > m22) {
        const double s = std::sqrt(1.0 + m00 - m11 - m22) * 2.0;
        q = {0.25 * s, (m01 + m10) / s, (m02 + m20) / s, (m21 - m12) / s};
    } else if (m11 > m22) {
        const double s = std::sqrt(1.0 + m11 - m00 - m22) * 2.0;
        q = {(m01 + m10) / s, 0.25 * s, (m12 + m21) / s, (m02 - m20) / s};
    } else {
        const double s = std::sqrt(1.0 + m22 - m00 - m11) * 2.0;
        q = {(m02 + m20) / s, (m12 + m21) / s, 0.25 * s, (m10 - m01) / s};
    }
    return qnormalize(q);
}

/// Deterministic generator (xorshift64*), identical on every platform.
class Rng {
public:
    explicit Rng(uint64_t seed) : s_(seed ? seed : 0x9E3779B97F4A7C15ull) {}
    uint64_t next() {
        s_ ^= s_ >> 12;
        s_ ^= s_ << 25;
        s_ ^= s_ >> 27;
        return s_ * 0x2545F4914F6CDD1Dull;
    }
    /// Uniform in [lo, hi), from 24 random bits (exact in float and double).
    double uniform(double lo, double hi) {
        const double u = static_cast<double>(next() >> 40) / 16777216.0;
        return lo + (hi - lo) * u;
    }

private:
    uint64_t s_;
};

} // namespace cmp
