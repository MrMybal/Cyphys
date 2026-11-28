#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace cyphys::math {

inline constexpr float kPi = 3.14159265358979323846f;
inline constexpr float kTwoPi = 6.28318530717958647692f;
inline constexpr float kHalfPi = 1.57079632679489661923f;
inline constexpr double kPiD = 3.14159265358979323846;

inline constexpr float kEpsilon = 1e-6f;
inline constexpr float kSmallEpsilon = 1e-12f;
inline constexpr double kEpsilonD = 1e-12;

[[nodiscard]] inline bool isFinite(float v) noexcept {
    return std::isfinite(v);
}

[[nodiscard]] inline bool isFinite(double v) noexcept {
    return std::isfinite(v);
}

[[nodiscard]] inline float canonicalZero(float v) noexcept {
    return (v == 0.0f) ? 0.0f : v;
}

[[nodiscard]] inline double canonicalZero(double v) noexcept {
    return (v == 0.0) ? 0.0 : v;
}

[[nodiscard]] inline float abs(float v) noexcept {
    return std::fabs(v);
}

[[nodiscard]] inline double abs(double v) noexcept {
    return std::fabs(v);
}

[[nodiscard]] inline float min(float a, float b) noexcept {
    return (a < b) ? a : b;
}

[[nodiscard]] inline float max(float a, float b) noexcept {
    return (a > b) ? a : b;
}

[[nodiscard]] inline double min(double a, double b) noexcept {
    return (a < b) ? a : b;
}

[[nodiscard]] inline double max(double a, double b) noexcept {
    return (a > b) ? a : b;
}

[[nodiscard]] inline float clamp(float v, float lo, float hi) noexcept {
    return min(max(v, lo), hi);
}

[[nodiscard]] inline double clamp(double v, double lo, double hi) noexcept {
    return min(max(v, lo), hi);
}

[[nodiscard]] inline float safeSqrt(float v) noexcept {
    return (v > 0.0f) ? std::sqrt(v) : 0.0f;
}

[[nodiscard]] inline double safeSqrt(double v) noexcept {
    return (v > 0.0) ? std::sqrt(v) : 0.0;
}

[[nodiscard]] inline float safeInvSqrt(float v, float fallback = 0.0f) noexcept {
    if (v <= kSmallEpsilon) {
        return fallback;
    }
    return 1.0f / std::sqrt(v);
}

[[nodiscard]] inline double safeInvSqrt(double v, double fallback = 0.0) noexcept {
    if (v <= 1e-24) {
        return fallback;
    }
    return 1.0 / std::sqrt(v);
}

[[nodiscard]] inline float safeDiv(float num, float den, float fallback = 0.0f) noexcept {
    if (std::fabs(den) <= kSmallEpsilon) {
        return fallback;
    }
    return num / den;
}

[[nodiscard]] inline double safeDiv(double num, double den, double fallback = 0.0) noexcept {
    if (std::fabs(den) <= 1e-24) {
        return fallback;
    }
    return num / den;
}

[[nodiscard]] inline float safeAcos(float v) noexcept {
    return std::acos(clamp(v, -1.0f, 1.0f));
}

[[nodiscard]] inline float safeAsin(float v) noexcept {
    return std::asin(clamp(v, -1.0f, 1.0f));
}

/// Deterministic fixed-tree pairwise summation (matches SIMD horizontal reduction tree).
[[nodiscard]] float deterministicSum(const float* values, size_t count) noexcept;

/// Deterministic square root / trig wrappers (never use approximate rcp/rsqrt).
[[nodiscard]] float detSin(float x) noexcept;
[[nodiscard]] float detCos(float x) noexcept;
[[nodiscard]] float detAtan2(float y, float x) noexcept;

} // namespace cyphys::math
