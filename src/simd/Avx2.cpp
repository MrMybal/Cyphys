// Cyphys' one remaining SIMD kernel: the 8-box overlap test of a BVH8 node, where AVX2 runs (it beats
// cyskalyr::overlapAabbs there; see TriangleMeshShape.cpp for the numbers).
#include "simd/SimdKernels.h"

#include <immintrin.h>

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
