#include "cyphys/core/Cpu.h"
#include "simd/SimdKernels.h"

namespace cyphys::simd {

void mulAddFloat(
    float* out,
    const float* a,
    const float* b,
    float scale,
    size_t count,
    CpuBackend backend) noexcept {
    const CpuBackend resolved = resolveBackend(backend);
    switch (resolved) {
#if defined(CYPHYS_HAS_AVX512) && CYPHYS_HAS_AVX512
    case CpuBackend::avx512:
        detail::mulAddFloatAvx512(out, a, b, scale, count);
        return;
#endif
#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
    case CpuBackend::avx2:
        detail::mulAddFloatAvx2(out, a, b, scale, count);
        return;
#endif
#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
    case CpuBackend::sse2:
        detail::mulAddFloatSse2(out, a, b, scale, count);
        return;
#endif
#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
    case CpuBackend::neon:
        detail::mulAddFloatNeon(out, a, b, scale, count);
        return;
#endif
    case CpuBackend::scalar:
    default:
        detail::mulAddFloatScalar(out, a, b, scale, count);
        return;
    }
}

float dotFloat(
    const float* a,
    const float* b,
    size_t count,
    CpuBackend backend) noexcept {
    const CpuBackend resolved = resolveBackend(backend);
    switch (resolved) {
#if defined(CYPHYS_HAS_AVX512) && CYPHYS_HAS_AVX512
    case CpuBackend::avx512:
        return detail::dotFloatAvx512(a, b, count);
#endif
#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
    case CpuBackend::avx2:
        return detail::dotFloatAvx2(a, b, count);
#endif
#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
    case CpuBackend::sse2:
        return detail::dotFloatSse2(a, b, count);
#endif
#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
    case CpuBackend::neon:
        return detail::dotFloatNeon(a, b, count);
#endif
    case CpuBackend::scalar:
    default:
        return detail::dotFloatScalar(a, b, count);
    }
}

uint32_t intersectRayAabb4(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[4],
    const float minY[4],
    const float minZ[4],
    const float maxX[4],
    const float maxY[4],
    const float maxZ[4],
    float outTMin[4],
    CpuBackend backend) noexcept {
    const CpuBackend resolved = resolveBackend(backend);
    switch (resolved) {
#if defined(CYPHYS_HAS_AVX512) && CYPHYS_HAS_AVX512
    case CpuBackend::avx512:
        return detail::intersectRayAabb4Avx512(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
#endif
#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
    case CpuBackend::avx2:
        return detail::intersectRayAabb4Avx2(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
#endif
#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
    case CpuBackend::sse2:
        return detail::intersectRayAabb4Sse2(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
#endif
#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
    case CpuBackend::neon:
        return detail::intersectRayAabb4Neon(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
#endif
    case CpuBackend::scalar:
    default:
        return detail::intersectRayAabb4Scalar(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
    }
}

uint32_t intersectRayAabb8(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[8],
    const float minY[8],
    const float minZ[8],
    const float maxX[8],
    const float maxY[8],
    const float maxZ[8],
    float outTMin[8],
    CpuBackend backend) noexcept {
    const CpuBackend resolved = resolveBackend(backend);
    switch (resolved) {
#if defined(CYPHYS_HAS_AVX512) && CYPHYS_HAS_AVX512
    case CpuBackend::avx512:
        return detail::intersectRayAabb8Avx512(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
#endif
#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
    case CpuBackend::avx2:
        return detail::intersectRayAabb8Avx2(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
#endif
#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
    case CpuBackend::sse2:
        return detail::intersectRayAabb8Sse2(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
#endif
#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
    case CpuBackend::neon:
        return detail::intersectRayAabb8Neon(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
#endif
    case CpuBackend::scalar:
    default:
        return detail::intersectRayAabb8Scalar(
            rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
    }
}

} // namespace cyphys::simd
