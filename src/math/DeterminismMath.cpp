#include "cyphys/math/DeterminismMath.h"

#include <cmath>
#include <limits>

namespace cyphys::math {

float deterministicSum(const float* values, size_t count) noexcept {
    if (!values || count == 0) {
        return 0.0f;
    }
    // Fixed 8-lane reduction tree matching SIMD horizontal reduction order.
    float lanes[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        lanes[0] += values[i + 0];
        lanes[1] += values[i + 1];
        lanes[2] += values[i + 2];
        lanes[3] += values[i + 3];
        lanes[4] += values[i + 4];
        lanes[5] += values[i + 5];
        lanes[6] += values[i + 6];
        lanes[7] += values[i + 7];
    }
    float total = ((lanes[0] + lanes[1]) + (lanes[2] + lanes[3]))
                + ((lanes[4] + lanes[5]) + (lanes[6] + lanes[7]));
    for (; i < count; ++i) {
        total += values[i];
    }
    return canonicalZero(total);
}

namespace {

constexpr double kPio2Hi = 1.57079632679489655800e+00;  // double nearest to pi/2
constexpr double kPio2Lo = 6.12323399573676603587e-17;  // pi/2 - kPio2Hi
constexpr double kInvPio2 = 6.36619772367581382433e-01;
constexpr double kPiHalfD = 1.57079632679489661923;
constexpr double kPiD_ = 3.14159265358979323846;
constexpr double kPiSixth = 0.52359877559829887308;
constexpr double kTanPi12 = 0.26794919243112270647;
constexpr double kSqrt3 = 1.73205080756887729353;

[[nodiscard]] double roundHalfAway(double v) noexcept {
    return v >= 0.0 ? std::floor(v + 0.5) : -std::floor(-v + 0.5);
}

// Taylor polynomials on [-pi/4, pi/4]; truncation error < 1e-15, far below float resolution.
[[nodiscard]] double sinPoly(double r) noexcept {
    const double r2 = r * r;
    double p = -1.0 / 1307674368000.0;
    p = p * r2 + 1.0 / 6227020800.0;
    p = p * r2 - 1.0 / 39916800.0;
    p = p * r2 + 1.0 / 362880.0;
    p = p * r2 - 1.0 / 5040.0;
    p = p * r2 + 1.0 / 120.0;
    p = p * r2 - 1.0 / 6.0;
    return r + (r * r2) * p;
}

[[nodiscard]] double cosPoly(double r) noexcept {
    const double r2 = r * r;
    double p = -1.0 / 87178291200.0;
    p = p * r2 + 1.0 / 479001600.0;
    p = p * r2 - 1.0 / 3628800.0;
    p = p * r2 + 1.0 / 40320.0;
    p = p * r2 - 1.0 / 720.0;
    p = p * r2 + 1.0 / 24.0;
    p = p * r2 - 0.5;
    return 1.0 + r2 * p;
}

/// Reduces x to r in [-pi/4, pi/4] with x = r + q * pi/2 (q taken mod 4). Returns false for NaN / inf.
[[nodiscard]] bool reduceQuadrant(double x, double& r, int& q) noexcept {
    if (!std::isfinite(x)) return false;
    if (!(std::fabs(x) < 1.0e9)) {
        x = std::fmod(x, 4.0 * kPio2Hi); // exact remainder: deterministic everywhere
    }
    const double k = roundHalfAway(x * kInvPio2);
    r = (x - k * kPio2Hi) - k * kPio2Lo;
    q = static_cast<int>(static_cast<long long>(k) & 3);
    return true;
}

/// atan(t) for t >= 0 (t may be +inf).
[[nodiscard]] double atanNonNegative(double t) noexcept {
    const bool inverted = t > 1.0;
    if (inverted) t = 1.0 / t;
    const bool shifted = t > kTanPi12;
    if (shifted) t = (t * kSqrt3 - 1.0) / (t + kSqrt3); // |t| <= tan(pi/12)
    const double t2 = t * t;
    double s = 0.0;
    for (int k = 13; k >= 0; --k) {
        const double coef = ((k & 1) ? -1.0 : 1.0) / static_cast<double>(2 * k + 1);
        s = s * t2 + coef;
    }
    double res = t * s;
    if (shifted) res += kPiSixth;
    if (inverted) res = kPiHalfD - res;
    return res;
}

[[nodiscard]] double atan2D(double y, double x) noexcept {
    if (std::isnan(x) || std::isnan(y)) return std::numeric_limits<double>::quiet_NaN();
    const bool yNeg = std::signbit(y);
    const bool xNeg = std::signbit(x);
    if (y == 0.0) {
        return xNeg ? (yNeg ? -kPiD_ : kPiD_) : y;
    }
    if (x == 0.0) {
        return yNeg ? -kPiHalfD : kPiHalfD;
    }
    const double ay = std::fabs(y);
    const double ax = std::fabs(x);
    double a;
    if (std::isinf(ay) && std::isinf(ax)) {
        a = 0.25 * kPiD_;
    } else {
        a = atanNonNegative(ay / ax);
    }
    if (xNeg) a = kPiD_ - a;
    return yNeg ? -a : a;
}

} // namespace

float detSin(float x) noexcept {
    double r = 0.0;
    int q = 0;
    if (!reduceQuadrant(static_cast<double>(x), r, q)) return std::numeric_limits<float>::quiet_NaN();
    double v;
    switch (q) {
    case 0: v = sinPoly(r); break;
    case 1: v = cosPoly(r); break;
    case 2: v = -sinPoly(r); break;
    default: v = -cosPoly(r); break;
    }
    return canonicalZero(static_cast<float>(v));
}

float detCos(float x) noexcept {
    double r = 0.0;
    int q = 0;
    if (!reduceQuadrant(static_cast<double>(x), r, q)) return std::numeric_limits<float>::quiet_NaN();
    double v;
    switch (q) {
    case 0: v = cosPoly(r); break;
    case 1: v = -sinPoly(r); break;
    case 2: v = -cosPoly(r); break;
    default: v = sinPoly(r); break;
    }
    return canonicalZero(static_cast<float>(v));
}

float detTan(float x) noexcept {
    double r = 0.0;
    int q = 0;
    if (!reduceQuadrant(static_cast<double>(x), r, q)) return std::numeric_limits<float>::quiet_NaN();
    const double s = sinPoly(r);
    const double c = cosPoly(r);
    const double v = (q & 1) ? -c / s : s / c;
    return canonicalZero(static_cast<float>(v));
}

float detAtan(float x) noexcept {
    if (std::isnan(x)) return x;
    const double a = atanNonNegative(std::fabs(static_cast<double>(x)));
    return canonicalZero(static_cast<float>(std::signbit(x) ? -a : a));
}

float detAtan2(float y, float x) noexcept {
    return canonicalZero(static_cast<float>(atan2D(static_cast<double>(y), static_cast<double>(x))));
}

float detAsin(float v) noexcept {
    const double d = static_cast<double>(v);
    if (!(d >= -1.0 && d <= 1.0)) return std::numeric_limits<float>::quiet_NaN();
    return canonicalZero(static_cast<float>(atan2D(d, std::sqrt((1.0 - d) * (1.0 + d)))));
}

float detAcos(float v) noexcept {
    const double d = static_cast<double>(v);
    if (!(d >= -1.0 && d <= 1.0)) return std::numeric_limits<float>::quiet_NaN();
    return canonicalZero(static_cast<float>(atan2D(std::sqrt((1.0 - d) * (1.0 + d)), d)));
}

} // namespace cyphys::math
