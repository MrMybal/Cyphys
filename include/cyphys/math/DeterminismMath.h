#pragma once

// Cyphys' scalar helpers. Every computation is CySkalyr's (cyskalyr::sqrt, sin, min...): the same
// bits on every compiler, operating system and CPU. The names stay until the public API moves to
// CySkalyr (migration phase 3); new code calls cyskalyr:: directly.

#include <cyskalyr/core/Constants.h>
#include <cyskalyr/core/Math.h>
#include <cyskalyr/core/Scalar.h>

#include <cstddef>
#include <cstdint>

#include "cyphys/math/FpStrictBegin.h"

namespace cyphys::math {

inline constexpr float kPi = cyskalyr::kPi;
inline constexpr float kTwoPi = cyskalyr::kTwoPi;
inline constexpr float kHalfPi = cyskalyr::kHalfPi;
inline constexpr double kPiD = cyskalyr::Constants<double>::pi;

inline constexpr float kEpsilon = 1e-6f;
inline constexpr float kSmallEpsilon = 1e-12f;
inline constexpr double kEpsilonD = 1e-12;

[[nodiscard]] inline bool isFinite(float v) noexcept { return cyskalyr::isFinite(v); }
[[nodiscard]] inline bool isFinite(double v) noexcept { return cyskalyr::isFinite(v); }

[[nodiscard]] inline float canonicalZero(float v) noexcept { return (v == 0.0f) ? 0.0f : v; }
[[nodiscard]] inline double canonicalZero(double v) noexcept { return (v == 0.0) ? 0.0 : v; }

[[nodiscard]] inline float abs(float v) noexcept { return cyskalyr::abs(v); }
[[nodiscard]] inline double abs(double v) noexcept { return cyskalyr::abs(v); }
[[nodiscard]] inline float min(float a, float b) noexcept { return (cyskalyr::min)(a, b); }
[[nodiscard]] inline float max(float a, float b) noexcept { return (cyskalyr::max)(a, b); }
[[nodiscard]] inline double min(double a, double b) noexcept { return (cyskalyr::min)(a, b); }
[[nodiscard]] inline double max(double a, double b) noexcept { return (cyskalyr::max)(a, b); }
/// Unlike cyskalyr::clamp, accepts lo > hi (the result is then hi), as Cyphys always did.
[[nodiscard]] inline float clamp(float v, float lo, float hi) noexcept { return min(max(v, lo), hi); }
[[nodiscard]] inline double clamp(double v, double lo, double hi) noexcept { return min(max(v, lo), hi); }

[[nodiscard]] inline float safeSqrt(float v) noexcept { return (v > 0.0f) ? cyskalyr::sqrt(v) : 0.0f; }
[[nodiscard]] inline double safeSqrt(double v) noexcept { return (v > 0.0) ? cyskalyr::sqrt(v) : 0.0; }

[[nodiscard]] inline float safeInvSqrt(float v, float fallback = 0.0f) noexcept {
    return (v <= kSmallEpsilon) ? fallback : 1.0f / cyskalyr::sqrt(v);
}
[[nodiscard]] inline double safeInvSqrt(double v, double fallback = 0.0) noexcept {
    return (v <= 1e-24) ? fallback : 1.0 / cyskalyr::sqrt(v);
}

[[nodiscard]] inline float safeDiv(float num, float den, float fallback = 0.0f) noexcept {
    return (cyskalyr::abs(den) <= kSmallEpsilon) ? fallback : num / den;
}
[[nodiscard]] inline double safeDiv(double num, double den, double fallback = 0.0) noexcept {
    return (cyskalyr::abs(den) <= 1e-24) ? fallback : num / den;
}

[[nodiscard]] inline float detSin(float x) noexcept { return cyskalyr::sin(x); }
[[nodiscard]] inline float detCos(float x) noexcept { return cyskalyr::cos(x); }
[[nodiscard]] inline float detTan(float x) noexcept { return cyskalyr::tan(x); }
[[nodiscard]] inline float detAtan(float x) noexcept { return cyskalyr::atan(x); }
[[nodiscard]] inline float detAtan2(float y, float x) noexcept { return cyskalyr::atan2(y, x); }
[[nodiscard]] inline float detAsin(float v) noexcept { return cyskalyr::asin(v); }
[[nodiscard]] inline float detAcos(float v) noexcept { return cyskalyr::acos(v); }

[[nodiscard]] inline float safeAcos(float v) noexcept { return cyskalyr::acos(clamp(v, -1.0f, 1.0f)); }
[[nodiscard]] inline float safeAsin(float v) noexcept { return cyskalyr::asin(clamp(v, -1.0f, 1.0f)); }

/// Deterministic fixed-tree pairwise summation (matches SIMD horizontal reduction tree).
[[nodiscard]] float deterministicSum(const float* values, size_t count) noexcept;

} // namespace cyphys::math

#include "cyphys/math/FpStrictEnd.h"
