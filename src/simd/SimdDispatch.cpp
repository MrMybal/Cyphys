#include "cyphys/core/Cpu.h"
#include "simd/SimdKernels.h"

#include <array>

namespace cyphys::simd {

namespace {

using MulAddFn = void (*)(float*, const float*, const float*, float, size_t) noexcept;
using DotFn = float (*)(const float*, const float*, size_t) noexcept;
using Ray4Fn = uint32_t (*)(const float[3], const float[3], float, const float[4], const float[4], const float[4],
                            const float[4], const float[4], const float[4], float[4]) noexcept;
using Ray8Fn = uint32_t (*)(const float[3], const float[3], float, const float[8], const float[8], const float[8],
                            const float[8], const float[8], const float[8], float[8]) noexcept;

struct KernelTable {
    MulAddFn mulAdd = &detail::mulAddFloatScalar;
    DotFn dot = &detail::dotFloatScalar;
    Ray4Fn ray4 = &detail::intersectRayAabb4Scalar;
    Ray8Fn ray8 = &detail::intersectRayAabb8Scalar;
};

KernelTable tableForResolved(CpuBackend resolved) noexcept {
    KernelTable t{};
    switch (resolved) {
#if defined(CYPHYS_HAS_AVX512) && CYPHYS_HAS_AVX512
    case CpuBackend::avx512:
        t.mulAdd = &detail::mulAddFloatAvx512;
        t.dot = &detail::dotFloatAvx512;
        t.ray4 = &detail::intersectRayAabb4Avx512;
        t.ray8 = &detail::intersectRayAabb8Avx512;
        break;
#endif
#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
    case CpuBackend::avx2:
        t.mulAdd = &detail::mulAddFloatAvx2;
        t.dot = &detail::dotFloatAvx2;
        t.ray4 = &detail::intersectRayAabb4Avx2;
        t.ray8 = &detail::intersectRayAabb8Avx2;
        break;
#endif
#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
    case CpuBackend::sse2:
        t.mulAdd = &detail::mulAddFloatSse2;
        t.dot = &detail::dotFloatSse2;
        t.ray4 = &detail::intersectRayAabb4Sse2;
        t.ray8 = &detail::intersectRayAabb8Sse2;
        break;
#endif
#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
    case CpuBackend::neon:
        t.mulAdd = &detail::mulAddFloatNeon;
        t.dot = &detail::dotFloatNeon;
        t.ray4 = &detail::intersectRayAabb4Neon;
        t.ray8 = &detail::intersectRayAabb8Neon;
        break;
#endif
    case CpuBackend::scalar:
    default:
        break;
    }
    return t;
}

constexpr size_t kBackendSlots = static_cast<size_t>(CpuBackend::sve) + 1;

/// Resolved once (CPU detection + availability checks), then a plain indexed load per call instead of
/// re-running resolveBackend() for every BVH node visited.
const std::array<KernelTable, kBackendSlots>& kernelTables() noexcept {
    static const std::array<KernelTable, kBackendSlots> tables = []() noexcept {
        std::array<KernelTable, kBackendSlots> out{};
        for (size_t i = 0; i < kBackendSlots; ++i) {
            out[i] = tableForResolved(resolveBackend(static_cast<CpuBackend>(i)));
        }
        return out;
    }();
    return tables;
}

[[nodiscard]] inline const KernelTable& kernelsFor(CpuBackend backend) noexcept {
    const size_t slot = static_cast<size_t>(backend);
    return kernelTables()[slot < kBackendSlots ? slot : static_cast<size_t>(CpuBackend::scalar)];
}

} // namespace

void mulAddFloat(
    float* out,
    const float* a,
    const float* b,
    float scale,
    size_t count,
    CpuBackend backend) noexcept {
    kernelsFor(backend).mulAdd(out, a, b, scale, count);
}

float dotFloat(
    const float* a,
    const float* b,
    size_t count,
    CpuBackend backend) noexcept {
    return kernelsFor(backend).dot(a, b, count);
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
    return kernelsFor(backend).ray4(rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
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
    return kernelsFor(backend).ray8(rayOrigin, rayInvDir, rayMaxT, minX, minY, minZ, maxX, maxY, maxZ, outTMin);
}

} // namespace cyphys::simd
