#pragma once

#include <cstdint>

namespace cyphys::simd::detail {

#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
// 8-wide AABB-vs-AABB overlap on SoA child bounds (BVH8 node): bit i set when child i overlaps [qMin, qMax]
// (touching boxes overlap, as in cyskalyr::overlaps). Comparisons only: the same masks as
// cyskalyr::overlapAabbs, which the BVH traversal uses where AVX2 does not run (see TriangleMeshShape.cpp).
uint32_t overlapAabb8Avx2(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                          const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept;
#endif

} // namespace cyphys::simd::detail
