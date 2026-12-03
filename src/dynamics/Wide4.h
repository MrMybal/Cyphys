// Four float lanes for the wide contact solver (src/dynamics/SolverLargeIsland.cpp).
//
// Determinism: every operation is lane-wise, correctly rounded IEEE-754 single precision (add, sub, mul, div,
// sqrt) or an exact selection (min, max, compare, select). SSE2, AArch64 NEON and the scalar fallback give the
// same bits for the same inputs, so a build with CYPHYS_ENABLE_SIMD=OFF matches a SIMD build (docs/Determinism.md).
// min / max follow the SSE rule on every path: max(a, b) = a > b ? a : b, min(a, b) = a < b ? a : b. No FMA, no
// reciprocal estimates.
#pragma once

#include <cmath>
#include <cstdint>
#include <cstring>

#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
#include <emmintrin.h>
#define CYPHYS_WIDE4_SSE2 1
#elif defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON && defined(__aarch64__)
#include <arm_neon.h>
#define CYPHYS_WIDE4_NEON 1
#endif

namespace cyphys::wide {

#if defined(CYPHYS_WIDE4_SSE2)

struct F4 {
    __m128 v;
};

inline F4 splat(float x) noexcept { return {_mm_set1_ps(x)}; }
inline F4 zero() noexcept { return {_mm_setzero_ps()}; }
inline F4 load(const float* p) noexcept { return {_mm_load_ps(p)}; }
inline void store(float* p, F4 a) noexcept { _mm_store_ps(p, a.v); }
inline F4 operator+(F4 a, F4 b) noexcept { return {_mm_add_ps(a.v, b.v)}; }
inline F4 operator-(F4 a, F4 b) noexcept { return {_mm_sub_ps(a.v, b.v)}; }
inline F4 operator*(F4 a, F4 b) noexcept { return {_mm_mul_ps(a.v, b.v)}; }
inline F4 operator/(F4 a, F4 b) noexcept { return {_mm_div_ps(a.v, b.v)}; }
inline F4 sqrt(F4 a) noexcept { return {_mm_sqrt_ps(a.v)}; }
inline F4 max(F4 a, F4 b) noexcept { return {_mm_max_ps(a.v, b.v)}; }
inline F4 min(F4 a, F4 b) noexcept { return {_mm_min_ps(a.v, b.v)}; }
/// All bits set where a > b, else zero.
inline F4 greater(F4 a, F4 b) noexcept { return {_mm_cmpgt_ps(a.v, b.v)}; }
inline F4 notEqual(F4 a, F4 b) noexcept { return {_mm_cmpneq_ps(a.v, b.v)}; }
/// mask ? a : b, lane by lane (mask from a comparison).
inline F4 select(F4 mask, F4 a, F4 b) noexcept {
    return {_mm_or_ps(_mm_and_ps(mask.v, a.v), _mm_andnot_ps(mask.v, b.v))};
}
inline F4 maskAnd(F4 a, F4 b) noexcept { return {_mm_and_ps(a.v, b.v)}; }
inline F4 maskOr(F4 a, F4 b) noexcept { return {_mm_or_ps(a.v, b.v)}; }
inline bool anyLane(F4 mask) noexcept { return _mm_movemask_ps(mask.v) != 0; }
/// Loads four floats at each of four addresses and transposes: a = lane k's p_k[0], b = p_k[1], ...
inline void loadTransposed(const float* p0, const float* p1, const float* p2, const float* p3,
                           F4& a, F4& b, F4& c, F4& d) noexcept {
    __m128 r0 = _mm_loadu_ps(p0), r1 = _mm_loadu_ps(p1), r2 = _mm_loadu_ps(p2), r3 = _mm_loadu_ps(p3);
    _MM_TRANSPOSE4_PS(r0, r1, r2, r3);
    a.v = r0;
    b.v = r1;
    c.v = r2;
    d.v = r3;
}
/// Inverse of loadTransposed: lane k of (a, b, c, d) goes to p[k][0..3]; a null p[k] is skipped.
inline void storeTransposed(float* const (&p)[4], F4 a, F4 b, F4 c, F4 d) noexcept {
    __m128 r0 = a.v, r1 = b.v, r2 = c.v, r3 = d.v;
    _MM_TRANSPOSE4_PS(r0, r1, r2, r3);
    if (p[0] != nullptr) _mm_storeu_ps(p[0], r0);
    if (p[1] != nullptr) _mm_storeu_ps(p[1], r1);
    if (p[2] != nullptr) _mm_storeu_ps(p[2], r2);
    if (p[3] != nullptr) _mm_storeu_ps(p[3], r3);
}

#elif defined(CYPHYS_WIDE4_NEON)

struct F4 {
    float32x4_t v;
};

inline F4 splat(float x) noexcept { return {vdupq_n_f32(x)}; }
inline F4 zero() noexcept { return {vdupq_n_f32(0.0f)}; }
inline F4 load(const float* p) noexcept { return {vld1q_f32(p)}; }
inline void store(float* p, F4 a) noexcept { vst1q_f32(p, a.v); }
inline F4 operator+(F4 a, F4 b) noexcept { return {vaddq_f32(a.v, b.v)}; }
inline F4 operator-(F4 a, F4 b) noexcept { return {vsubq_f32(a.v, b.v)}; }
inline F4 operator*(F4 a, F4 b) noexcept { return {vmulq_f32(a.v, b.v)}; }
inline F4 operator/(F4 a, F4 b) noexcept { return {vdivq_f32(a.v, b.v)}; }
inline F4 sqrt(F4 a) noexcept { return {vsqrtq_f32(a.v)}; }
// vmaxq_f32 / vminq_f32 treat signed zeros and NaN differently from SSE: use compare + select instead.
inline F4 greater(F4 a, F4 b) noexcept { return {vreinterpretq_f32_u32(vcgtq_f32(a.v, b.v))}; }
inline F4 notEqual(F4 a, F4 b) noexcept { return {vreinterpretq_f32_u32(vmvnq_u32(vceqq_f32(a.v, b.v)))}; }
inline F4 select(F4 mask, F4 a, F4 b) noexcept {
    return {vbslq_f32(vreinterpretq_u32_f32(mask.v), a.v, b.v)};
}
inline F4 max(F4 a, F4 b) noexcept { return select(greater(a, b), a, b); }
inline F4 min(F4 a, F4 b) noexcept { return select(greater(b, a), a, b); }
inline F4 maskAnd(F4 a, F4 b) noexcept {
    return {vreinterpretq_f32_u32(vandq_u32(vreinterpretq_u32_f32(a.v), vreinterpretq_u32_f32(b.v)))};
}
inline F4 maskOr(F4 a, F4 b) noexcept {
    return {vreinterpretq_f32_u32(vorrq_u32(vreinterpretq_u32_f32(a.v), vreinterpretq_u32_f32(b.v)))};
}
inline bool anyLane(F4 mask) noexcept { return vmaxvq_u32(vreinterpretq_u32_f32(mask.v)) != 0; }
/// Loads four floats at each of four addresses and transposes: a = lane k's p_k[0], b = p_k[1], ...
inline void loadTransposed(const float* p0, const float* p1, const float* p2, const float* p3,
                           F4& a, F4& b, F4& c, F4& d) noexcept {
    const float* p[4] = {p0, p1, p2, p3};
    alignas(16) float t[4][4];
    for (int lane = 0; lane < 4; ++lane) {
        for (int i = 0; i < 4; ++i) t[i][lane] = p[lane][i];
    }
    a = load(t[0]);
    b = load(t[1]);
    c = load(t[2]);
    d = load(t[3]);
}
/// Inverse of loadTransposed: lane k of (a, b, c, d) goes to p[k][0..3]; a null p[k] is skipped.
inline void storeTransposed(float* const (&p)[4], F4 a, F4 b, F4 c, F4 d) noexcept {
    alignas(16) float t[4][4];
    store(t[0], a);
    store(t[1], b);
    store(t[2], c);
    store(t[3], d);
    for (int lane = 0; lane < 4; ++lane) {
        if (p[lane] == nullptr) continue;
        for (int i = 0; i < 4; ++i) p[lane][i] = t[i][lane];
    }
}

#else

struct F4 {
    float v[4];
};

namespace detail {
inline float bitsToFloat(uint32_t u) noexcept {
    float f;
    std::memcpy(&f, &u, sizeof(f));
    return f;
}
inline uint32_t floatToBits(float f) noexcept {
    uint32_t u;
    std::memcpy(&u, &f, sizeof(u));
    return u;
}
inline float maskFrom(bool b) noexcept { return bitsToFloat(b ? 0xFFFFFFFFu : 0u); }
} // namespace detail

inline F4 splat(float x) noexcept { return {{x, x, x, x}}; }
inline F4 zero() noexcept { return splat(0.0f); }
inline F4 load(const float* p) noexcept { return {{p[0], p[1], p[2], p[3]}}; }
inline void store(float* p, F4 a) noexcept {
    for (int i = 0; i < 4; ++i) p[i] = a.v[i];
}
#define CYPHYS_WIDE4_BINOP(op)                                   \
    inline F4 operator op(F4 a, F4 b) noexcept {                 \
        return {{a.v[0] op b.v[0], a.v[1] op b.v[1], a.v[2] op b.v[2], a.v[3] op b.v[3]}}; \
    }
CYPHYS_WIDE4_BINOP(+)
CYPHYS_WIDE4_BINOP(-)
CYPHYS_WIDE4_BINOP(*)
CYPHYS_WIDE4_BINOP(/)
#undef CYPHYS_WIDE4_BINOP
inline F4 sqrt(F4 a) noexcept {
    return {{std::sqrt(a.v[0]), std::sqrt(a.v[1]), std::sqrt(a.v[2]), std::sqrt(a.v[3])}};
}
inline F4 max(F4 a, F4 b) noexcept {
    F4 r;
    for (int i = 0; i < 4; ++i) r.v[i] = a.v[i] > b.v[i] ? a.v[i] : b.v[i];
    return r;
}
inline F4 min(F4 a, F4 b) noexcept {
    F4 r;
    for (int i = 0; i < 4; ++i) r.v[i] = a.v[i] < b.v[i] ? a.v[i] : b.v[i];
    return r;
}
inline F4 greater(F4 a, F4 b) noexcept {
    F4 r;
    for (int i = 0; i < 4; ++i) r.v[i] = detail::maskFrom(a.v[i] > b.v[i]);
    return r;
}
inline F4 notEqual(F4 a, F4 b) noexcept {
    F4 r;
    for (int i = 0; i < 4; ++i) r.v[i] = detail::maskFrom(a.v[i] != b.v[i]);
    return r;
}
inline F4 select(F4 mask, F4 a, F4 b) noexcept {
    F4 r;
    for (int i = 0; i < 4; ++i) {
        const uint32_t m = detail::floatToBits(mask.v[i]);
        r.v[i] = detail::bitsToFloat((detail::floatToBits(a.v[i]) & m) | (detail::floatToBits(b.v[i]) & ~m));
    }
    return r;
}
inline F4 maskAnd(F4 a, F4 b) noexcept {
    F4 r;
    for (int i = 0; i < 4; ++i) r.v[i] = detail::bitsToFloat(detail::floatToBits(a.v[i]) & detail::floatToBits(b.v[i]));
    return r;
}
inline F4 maskOr(F4 a, F4 b) noexcept {
    F4 r;
    for (int i = 0; i < 4; ++i) r.v[i] = detail::bitsToFloat(detail::floatToBits(a.v[i]) | detail::floatToBits(b.v[i]));
    return r;
}
inline bool anyLane(F4 mask) noexcept {
    for (int i = 0; i < 4; ++i) {
        if (detail::floatToBits(mask.v[i]) != 0u) return true;
    }
    return false;
}
/// Loads four floats at each of four addresses and transposes: a = lane k's p_k[0], b = p_k[1], ...
inline void loadTransposed(const float* p0, const float* p1, const float* p2, const float* p3,
                           F4& a, F4& b, F4& c, F4& d) noexcept {
    const float* p[4] = {p0, p1, p2, p3};
    alignas(16) float t[4][4];
    for (int lane = 0; lane < 4; ++lane) {
        for (int i = 0; i < 4; ++i) t[i][lane] = p[lane][i];
    }
    a = load(t[0]);
    b = load(t[1]);
    c = load(t[2]);
    d = load(t[3]);
}
/// Inverse of loadTransposed: lane k of (a, b, c, d) goes to p[k][0..3]; a null p[k] is skipped.
inline void storeTransposed(float* const (&p)[4], F4 a, F4 b, F4 c, F4 d) noexcept {
    alignas(16) float t[4][4];
    store(t[0], a);
    store(t[1], b);
    store(t[2], c);
    store(t[3], d);
    for (int lane = 0; lane < 4; ++lane) {
        if (p[lane] == nullptr) continue;
        for (int i = 0; i < 4; ++i) p[lane][i] = t[i][lane];
    }
}

#endif

/// Three F4: one vector component per member, four lanes each.
struct V4 {
    F4 x, y, z;
};

inline V4 operator+(const V4& a, const V4& b) noexcept { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V4 operator-(const V4& a, const V4& b) noexcept { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V4 operator*(const V4& a, F4 s) noexcept { return {a.x * s, a.y * s, a.z * s}; }
inline V4 operator*(F4 s, const V4& a) noexcept { return {a.x * s, a.y * s, a.z * s}; }
inline F4 dot(const V4& a, const V4& b) noexcept { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V4 cross(const V4& a, const V4& b) noexcept {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

/// 3x3 matrix by columns like cyskalyr::Mat3: m[0..2] = c0, m[3..5] = c1, m[6..8] = c2; four lanes per entry.
struct M4 {
    F4 m[9];
};

/// Same operation order as cyskalyr::Mat3 * Vec3: (c0 * v.x + c1 * v.y) + c2 * v.z.
inline V4 mul(const M4& a, const V4& v) noexcept {
    return {a.m[0] * v.x + a.m[3] * v.y + a.m[6] * v.z,
            a.m[1] * v.x + a.m[4] * v.y + a.m[7] * v.z,
            a.m[2] * v.x + a.m[5] * v.y + a.m[8] * v.z};
}

} // namespace cyphys::wide
