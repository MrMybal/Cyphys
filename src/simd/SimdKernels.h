#pragma once

#include <cstddef>
#include <cstdint>

namespace cyphys::simd::detail {

// 8-wide AABB-vs-AABB overlap on SoA child bounds (BVH8 node): bit i set when child i overlaps [qMin, qMax].
// Comparisons only, so every backend returns bit-identical masks. Dispatched by the BVH traversal itself
// (backend resolved once per query, see TriangleMeshShape.cpp).
uint32_t overlapAabb8Scalar(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                            const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept;
#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
uint32_t overlapAabb8Sse2(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                          const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept;
#endif
#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
uint32_t overlapAabb8Avx2(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                          const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept;
#endif
#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
uint32_t overlapAabb8Neon(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                          const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept;
#endif

void mulAddFloatScalar(float* out, const float* a, const float* b, float scale, size_t count) noexcept;
float dotFloatScalar(const float* a, const float* b, size_t count) noexcept;
uint32_t intersectRayAabb4Scalar(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[4],
    const float minY[4],
    const float minZ[4],
    const float maxX[4],
    const float maxY[4],
    const float maxZ[4],
    float outTMin[4]) noexcept;
uint32_t intersectRayAabb8Scalar(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[8],
    const float minY[8],
    const float minZ[8],
    const float maxX[8],
    const float maxY[8],
    const float maxZ[8],
    float outTMin[8]) noexcept;

#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
void mulAddFloatSse2(float* out, const float* a, const float* b, float scale, size_t count) noexcept;
float dotFloatSse2(const float* a, const float* b, size_t count) noexcept;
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
    float outTMin[4]) noexcept;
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
    float outTMin[8]) noexcept;
#endif

#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
void mulAddFloatAvx2(float* out, const float* a, const float* b, float scale, size_t count) noexcept;
float dotFloatAvx2(const float* a, const float* b, size_t count) noexcept;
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
    float outTMin[4]) noexcept;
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
    float outTMin[8]) noexcept;
#endif

#if defined(CYPHYS_HAS_AVX512) && CYPHYS_HAS_AVX512
void mulAddFloatAvx512(float* out, const float* a, const float* b, float scale, size_t count) noexcept;
float dotFloatAvx512(const float* a, const float* b, size_t count) noexcept;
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
    float outTMin[4]) noexcept;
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
    float outTMin[8]) noexcept;
#endif

#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
void mulAddFloatNeon(float* out, const float* a, const float* b, float scale, size_t count) noexcept;
float dotFloatNeon(const float* a, const float* b, size_t count) noexcept;
uint32_t intersectRayAabb4Neon(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[4],
    const float minY[4],
    const float minZ[4],
    const float maxX[4],
    const float maxY[4],
    const float maxZ[4],
    float outTMin[4]) noexcept;
uint32_t intersectRayAabb8Neon(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[8],
    const float minY[8],
    const float minZ[8],
    const float maxX[8],
    const float maxY[8],
    const float maxZ[8],
    float outTMin[8]) noexcept;
#endif

} // namespace cyphys::simd::detail
