// Cyphys - core/FpMode.h (internal)
// The arithmetic of the hot paths of the solver and the joints, chosen by CYPHYS_DETERMINISTIC:
// - 1 (default): CySkalyr's exact functions, the same bits on every compiler and CPU;
// - 0: CySkalyr's cyskalyr::fast functions, an accuracy rather than bits (the reciprocal square
//   root estimate of the CPU refined once, short sine polynomials, fused multiply-adds where the
//   target has them). Results then depend on the compiler, its options and the CPU; on one build
//   and one machine they stay the same from run to run and across thread counts.
//
// Only code that runs per body or per constraint and per substep goes through here; setup code
// keeps the exact functions in both modes.
#pragma once

#include <cyskalyr/core/FastMath.h>
#include <cyskalyr/core/Math.h>
#include <cyskalyr/linear/Quat.h>
#include <cyskalyr/linear/Vec3.h>

namespace cyphys::fpm {

#if defined(CYPHYS_DETERMINISTIC) && !CYPHYS_DETERMINISTIC
inline constexpr bool kExact = false;
#else
inline constexpr bool kExact = true;
#endif

[[nodiscard]] inline cyskalyr::Vec3 rotate(const cyskalyr::Quat& q, const cyskalyr::Vec3& v) noexcept {
    if constexpr (kExact) {
        return cyskalyr::rotate(q, v);
    } else {
        return cyskalyr::fast::rotate(q, v);
    }
}

[[nodiscard]] inline cyskalyr::Quat multiply(const cyskalyr::Quat& a, const cyskalyr::Quat& b) noexcept {
    if constexpr (kExact) {
        return a * b;
    } else {
        return cyskalyr::fast::multiply(a, b);
    }
}

/// cyskalyr::normalizeOr(q, fallback, minLength): q / |q|, or fallback when |q| <= minLength or is not finite.
[[nodiscard]] inline cyskalyr::Quat normalizeOr(const cyskalyr::Quat& q, const cyskalyr::Quat& fallback,
                                                float minLength) noexcept {
    if constexpr (kExact) {
        return cyskalyr::normalizeOr(q, fallback, minLength);
    } else {
        const float squared = cyskalyr::lengthSquared(q);
        // minLength^2 is a normal f32 for every tolerance used here, as fast::normalize requires.
        if (!(squared > minLength * minLength) || !cyskalyr::isFinite(squared)) {
            return fallback;
        }
        return cyskalyr::fast::normalize(q);
    }
}

/// cyskalyr::normalizeOr(v, fallback, minLength): v / |v|, or fallback when |v| <= minLength or is not finite.
[[nodiscard]] inline cyskalyr::Vec3 normalizeOr(const cyskalyr::Vec3& v, const cyskalyr::Vec3& fallback,
                                                float minLength) noexcept {
    if constexpr (kExact) {
        return cyskalyr::normalizeOr(v, fallback, minLength);
    } else {
        const float squared = cyskalyr::lengthSquared(v);
        if (!(squared > minLength * minLength) || !cyskalyr::isFinite(squared)) {
            return fallback;
        }
        return cyskalyr::fast::normalize(v);
    }
}

[[nodiscard]] inline float atan2(float y, float x) noexcept {
    if constexpr (kExact) {
        return cyskalyr::atan2(y, x);
    } else {
        return cyskalyr::fast::atan2(y, x);
    }
}

/// cyskalyr::integrateRotation(q, w, dt): q turned by the rotation vector w dt, normalised.
[[nodiscard]] inline cyskalyr::Quat integrateRotation(const cyskalyr::Quat& q, const cyskalyr::Vec3& w,
                                                      float dt) noexcept {
    if constexpr (kExact) {
        return cyskalyr::integrateRotation(q, w, dt);
    } else {
        const cyskalyr::Vec3 turn = w * dt;
        const float angleSquared = cyskalyr::lengthSquared(turn);
        if (!(angleSquared >= cyskalyr::Constants<float>::minPositive) || !cyskalyr::isFinite(angleSquared)) {
            return q;
        }
        const float angle = cyskalyr::sqrt(angleSquared);
        const cyskalyr::SinCos<float> half = cyskalyr::fast::sinCos(angle * 0.5f);
        const float scale = half.sin / angle;
        const cyskalyr::Quat delta{turn.x * scale, turn.y * scale, turn.z * scale, half.cos};
        return cyskalyr::fast::normalize(cyskalyr::fast::multiply(delta, q));
    }
}

} // namespace cyphys::fpm
