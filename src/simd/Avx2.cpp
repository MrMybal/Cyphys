#include "simd/SimdKernels.h"

#include <immintrin.h>

namespace cyphys::simd::detail {

void mulAddFloatAvx2(float* out, const float* a, const float* b, float scale, size_t count) noexcept {
    const __m256 vScale = _mm256_set1_ps(scale);
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        const __m256 va = _mm256_loadu_ps(a + i);
        const __m256 vb = _mm256_loadu_ps(b + i);
        const __m256 vp = _mm256_mul_ps(vb, vScale);
        const __m256 vr = _mm256_add_ps(va, vp);
        _mm256_storeu_ps(out + i, vr);
    }
    for (; i < count; ++i) {
        const float prod = b[i] * scale;
        out[i] = a[i] + prod;
    }
}

float dotFloatAvx2(const float* a, const float* b, size_t count) noexcept {
    __m256 acc = _mm256_setzero_ps();
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        const __m256 va = _mm256_loadu_ps(a + i);
        const __m256 vb = _mm256_loadu_ps(b + i);
        const __m256 vp = _mm256_mul_ps(va, vb);
        acc = _mm256_add_ps(acc, vp);
    }
    alignas(32) float lanes[8];
    _mm256_store_ps(lanes, acc);
    float total = ((lanes[0] + lanes[1]) + (lanes[2] + lanes[3]))
                + ((lanes[4] + lanes[5]) + (lanes[6] + lanes[7]));
    for (; i < count; ++i) {
        const float prod = a[i] * b[i];
        total = total + prod;
    }
    return (total == 0.0f) ? 0.0f : total;
}

uint32_t intersectRayAabb4Avx2(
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
    return intersectRayAabb4Sse2(
        rayOrigin, rayInvDir, rayMaxT,
        minX, minY, minZ, maxX, maxY, maxZ, outTMin);
}

uint32_t intersectRayAabb8Avx2(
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
    const __m256 ox = _mm256_set1_ps(rayOrigin[0]);
    const __m256 oy = _mm256_set1_ps(rayOrigin[1]);
    const __m256 oz = _mm256_set1_ps(rayOrigin[2]);
    const __m256 ix = _mm256_set1_ps(rayInvDir[0]);
    const __m256 iy = _mm256_set1_ps(rayInvDir[1]);
    const __m256 iz = _mm256_set1_ps(rayInvDir[2]);

    const __m256 tx1 = _mm256_mul_ps(_mm256_sub_ps(_mm256_loadu_ps(minX), ox), ix);
    const __m256 tx2 = _mm256_mul_ps(_mm256_sub_ps(_mm256_loadu_ps(maxX), ox), ix);
    __m256 tmin = _mm256_min_ps(tx1, tx2);
    __m256 tmax = _mm256_max_ps(tx1, tx2);

    const __m256 ty1 = _mm256_mul_ps(_mm256_sub_ps(_mm256_loadu_ps(minY), oy), iy);
    const __m256 ty2 = _mm256_mul_ps(_mm256_sub_ps(_mm256_loadu_ps(maxY), oy), iy);
    tmin = _mm256_max_ps(tmin, _mm256_min_ps(ty1, ty2));
    tmax = _mm256_min_ps(tmax, _mm256_max_ps(ty1, ty2));

    const __m256 tz1 = _mm256_mul_ps(_mm256_sub_ps(_mm256_loadu_ps(minZ), oz), iz);
    const __m256 tz2 = _mm256_mul_ps(_mm256_sub_ps(_mm256_loadu_ps(maxZ), oz), iz);
    tmin = _mm256_max_ps(tmin, _mm256_min_ps(tz1, tz2));
    tmax = _mm256_min_ps(tmax, _mm256_max_ps(tz1, tz2));

    const __m256 clampedMin = _mm256_max_ps(_mm256_setzero_ps(), tmin);
    _mm256_storeu_ps(outTMin, clampedMin);

    const __m256 cond1 = _mm256_cmp_ps(tmax, clampedMin, _CMP_GE_OQ);
    const __m256 cond2 = _mm256_cmp_ps(clampedMin, _mm256_set1_ps(rayMaxT), _CMP_LE_OQ);
    return static_cast<uint32_t>(_mm256_movemask_ps(_mm256_and_ps(cond1, cond2)));
}

} // namespace cyphys::simd::detail

namespace cyphys::simd::detail {

uint32_t overlapAabb8Avx2(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                          const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept {
    __m256 m = _mm256_and_ps(_mm256_cmp_ps(_mm256_loadu_ps(minX), _mm256_set1_ps(qMax[0]), _CMP_LE_OQ),
                             _mm256_cmp_ps(_mm256_loadu_ps(maxX), _mm256_set1_ps(qMin[0]), _CMP_GE_OQ));
    m = _mm256_and_ps(m, _mm256_cmp_ps(_mm256_loadu_ps(minY), _mm256_set1_ps(qMax[1]), _CMP_LE_OQ));
    m = _mm256_and_ps(m, _mm256_cmp_ps(_mm256_loadu_ps(maxY), _mm256_set1_ps(qMin[1]), _CMP_GE_OQ));
    m = _mm256_and_ps(m, _mm256_cmp_ps(_mm256_loadu_ps(minZ), _mm256_set1_ps(qMax[2]), _CMP_LE_OQ));
    m = _mm256_and_ps(m, _mm256_cmp_ps(_mm256_loadu_ps(maxZ), _mm256_set1_ps(qMin[2]), _CMP_GE_OQ));
    return static_cast<uint32_t>(_mm256_movemask_ps(m));
}

} // namespace cyphys::simd::detail