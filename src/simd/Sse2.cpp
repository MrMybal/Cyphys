#include "simd/SimdKernels.h"

#include <emmintrin.h>

namespace cyphys::simd::detail {

void mulAddFloatSse2(float* out, const float* a, const float* b, float scale, size_t count) noexcept {
    const __m128 vScale = _mm_set1_ps(scale);
    size_t i = 0;
    for (; i + 4 <= count; i += 4) {
        const __m128 va = _mm_loadu_ps(a + i);
        const __m128 vb = _mm_loadu_ps(b + i);
        const __m128 vp = _mm_mul_ps(vb, vScale);
        const __m128 vr = _mm_add_ps(va, vp);
        _mm_storeu_ps(out + i, vr);
    }
    for (; i < count; ++i) {
        const float prod = b[i] * scale;
        out[i] = a[i] + prod;
    }
}

float dotFloatSse2(const float* a, const float* b, size_t count) noexcept {
    __m128 acc0 = _mm_setzero_ps();
    __m128 acc1 = _mm_setzero_ps();
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        acc0 = _mm_add_ps(acc0, _mm_mul_ps(_mm_loadu_ps(a + i), _mm_loadu_ps(b + i)));
        acc1 = _mm_add_ps(acc1, _mm_mul_ps(_mm_loadu_ps(a + i + 4), _mm_loadu_ps(b + i + 4)));
    }
    alignas(16) float lo[4];
    alignas(16) float hi[4];
    _mm_store_ps(lo, acc0);
    _mm_store_ps(hi, acc1);
    float total = ((lo[0] + lo[1]) + (lo[2] + lo[3]))
                + ((hi[0] + hi[1]) + (hi[2] + hi[3]));
    for (; i < count; ++i) {
        const float prod = a[i] * b[i];
        total = total + prod;
    }
    return (total == 0.0f) ? 0.0f : total;
}

uint32_t intersectRayAabb4Sse2(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[4],
    const float minY[4],
    const float minZ[4],
    const float maxX[4],
    const float maxY[4],
    const float maxZ[4],
    float outTMin[4]) noexcept {
    const __m128 ox = _mm_set1_ps(rayOrigin[0]);
    const __m128 oy = _mm_set1_ps(rayOrigin[1]);
    const __m128 oz = _mm_set1_ps(rayOrigin[2]);
    const __m128 ix = _mm_set1_ps(rayInvDir[0]);
    const __m128 iy = _mm_set1_ps(rayInvDir[1]);
    const __m128 iz = _mm_set1_ps(rayInvDir[2]);

    const __m128 tx1 = _mm_mul_ps(_mm_sub_ps(_mm_loadu_ps(minX), ox), ix);
    const __m128 tx2 = _mm_mul_ps(_mm_sub_ps(_mm_loadu_ps(maxX), ox), ix);
    __m128 tmin = _mm_min_ps(tx1, tx2);
    __m128 tmax = _mm_max_ps(tx1, tx2);

    const __m128 ty1 = _mm_mul_ps(_mm_sub_ps(_mm_loadu_ps(minY), oy), iy);
    const __m128 ty2 = _mm_mul_ps(_mm_sub_ps(_mm_loadu_ps(maxY), oy), iy);
    tmin = _mm_max_ps(tmin, _mm_min_ps(ty1, ty2));
    tmax = _mm_min_ps(tmax, _mm_max_ps(ty1, ty2));

    const __m128 tz1 = _mm_mul_ps(_mm_sub_ps(_mm_loadu_ps(minZ), oz), iz);
    const __m128 tz2 = _mm_mul_ps(_mm_sub_ps(_mm_loadu_ps(maxZ), oz), iz);
    tmin = _mm_max_ps(tmin, _mm_min_ps(tz1, tz2));
    tmax = _mm_min_ps(tmax, _mm_max_ps(tz1, tz2));

    const __m128 clampedMin = _mm_max_ps(_mm_setzero_ps(), tmin);
    _mm_storeu_ps(outTMin, clampedMin);

    const __m128 cond1 = _mm_cmpge_ps(tmax, clampedMin);
    const __m128 cond2 = _mm_cmple_ps(clampedMin, _mm_set1_ps(rayMaxT));
    return static_cast<uint32_t>(_mm_movemask_ps(_mm_and_ps(cond1, cond2)));
}

uint32_t intersectRayAabb8Sse2(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[8],
    const float minY[8],
    const float minZ[8],
    const float maxX[8],
    const float maxY[8],
    const float maxZ[8],
    float outTMin[8]) noexcept {
    const uint32_t lo = intersectRayAabb4Sse2(
        rayOrigin, rayInvDir, rayMaxT,
        minX, minY, minZ, maxX, maxY, maxZ, outTMin);
    const uint32_t hi = intersectRayAabb4Sse2(
        rayOrigin, rayInvDir, rayMaxT,
        minX + 4, minY + 4, minZ + 4, maxX + 4, maxY + 4, maxZ + 4, outTMin + 4);
    return lo | (hi << 4);
}

} // namespace cyphys::simd::detail

namespace cyphys::simd::detail {

namespace {

inline __m128 overlap4Sse2(const float qMin[3], const float qMax[3], const float* minX, const float* minY,
                           const float* minZ, const float* maxX, const float* maxY, const float* maxZ) noexcept {
    __m128 m = _mm_and_ps(_mm_cmple_ps(_mm_loadu_ps(minX), _mm_set1_ps(qMax[0])),
                          _mm_cmpge_ps(_mm_loadu_ps(maxX), _mm_set1_ps(qMin[0])));
    m = _mm_and_ps(m, _mm_cmple_ps(_mm_loadu_ps(minY), _mm_set1_ps(qMax[1])));
    m = _mm_and_ps(m, _mm_cmpge_ps(_mm_loadu_ps(maxY), _mm_set1_ps(qMin[1])));
    m = _mm_and_ps(m, _mm_cmple_ps(_mm_loadu_ps(minZ), _mm_set1_ps(qMax[2])));
    m = _mm_and_ps(m, _mm_cmpge_ps(_mm_loadu_ps(maxZ), _mm_set1_ps(qMin[2])));
    return m;
}

} // namespace

uint32_t overlapAabb8Sse2(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                          const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept {
    const uint32_t lo = static_cast<uint32_t>(_mm_movemask_ps(overlap4Sse2(qMin, qMax, minX, minY, minZ, maxX, maxY, maxZ)));
    const uint32_t hi = static_cast<uint32_t>(_mm_movemask_ps(
        overlap4Sse2(qMin, qMax, minX + 4, minY + 4, minZ + 4, maxX + 4, maxY + 4, maxZ + 4)));
    return lo | (hi << 4);
}

} // namespace cyphys::simd::detail