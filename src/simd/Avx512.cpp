#include "simd/SimdKernels.h"

#include <immintrin.h>

namespace cyphys::simd::detail {

void mulAddFloatAvx512(float* out, const float* a, const float* b, float scale, size_t count) noexcept {
    const __m512 vScale = _mm512_set1_ps(scale);
    size_t i = 0;
    for (; i + 16 <= count; i += 16) {
        const __m512 va = _mm512_loadu_ps(a + i);
        const __m512 vb = _mm512_loadu_ps(b + i);
        const __m512 vp = _mm512_mul_ps(vb, vScale);
        const __m512 vr = _mm512_add_ps(va, vp);
        _mm512_storeu_ps(out + i, vr);
    }
    for (; i < count; ++i) {
        const float prod = b[i] * scale;
        out[i] = a[i] + prod;
    }
}

float dotFloatAvx512(const float* a, const float* b, size_t count) noexcept {
    // Use 8-wide lane accumulator identical to Scalar & AVX2 to guarantee bit-exact parity.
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

uint32_t intersectRayAabb4Avx512(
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

    const __mmask8 m1 = _mm_cmp_ps_mask(tmax, clampedMin, _CMP_GE_OQ);
    const __mmask8 m2 = _mm_cmp_ps_mask(clampedMin, _mm_set1_ps(rayMaxT), _CMP_LE_OQ);
    return static_cast<uint32_t>(m1 & m2);
}

uint32_t intersectRayAabb8Avx512(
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

    const __mmask8 m1 = _mm256_cmp_ps_mask(tmax, clampedMin, _CMP_GE_OQ);
    const __mmask8 m2 = _mm256_cmp_ps_mask(clampedMin, _mm256_set1_ps(rayMaxT), _CMP_LE_OQ);
    return static_cast<uint32_t>(m1 & m2);
}

} // namespace cyphys::simd::detail
