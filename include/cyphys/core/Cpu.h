#pragma once

#include <cstddef>
#include <cstdint>

namespace cyphys {

enum class Architecture : uint8_t {
    unknown = 0,
    x86,
    x64,
    arm32,
    arm64,
};

enum class CpuBackend : uint8_t {
    automatic = 0,
    scalar,
    sse2,
    avx2,
    avx512,
    neon,
    sve,
};

struct CpuFeatures {
    Architecture architecture = Architecture::unknown;
    bool sse2 = false;
    bool avx2 = false;
    bool avx512 = false;
    bool neon = false;
    bool sve = false;
};

struct CompiledBackends {
    bool sse2 = false;
    bool avx2 = false;
    bool avx512 = false;
    bool neon = false;
    bool sve = false;
};

/// Query CPU + OS register-state SIMD capabilities.
[[nodiscard]] CpuFeatures detectCpuFeatures() noexcept;

/// Returns which SIMD backends were compiled into this binary.
[[nodiscard]] CompiledBackends compiledBackends() noexcept;

/// Returns whether a backend is both compiled in and supported by the host CPU/OS.
[[nodiscard]] bool isBackendAvailable(CpuBackend backend) noexcept;

/// Resolves CpuBackend::automatic or validates a requested backend, falling back safely to scalar.
[[nodiscard]] CpuBackend resolveBackend(CpuBackend requested = CpuBackend::automatic) noexcept;

[[nodiscard]] const char* backendName(CpuBackend backend) noexcept;

/// SIMD-accelerated vector batch operations (strictly deterministic parity with scalar).
namespace simd {

/// Computes out[i] = a[i] + b[i] * scale for float arrays (deterministic, no implicit FMA).
void mulAddFloat(
    float* out,
    const float* a,
    const float* b,
    float scale,
    size_t count,
    CpuBackend backend = CpuBackend::automatic) noexcept;

/// Deterministic fixed-tree dot product of float arrays (bit-exact parity across backends).
[[nodiscard]] float dotFloat(
    const float* a,
    const float* b,
    size_t count,
    CpuBackend backend = CpuBackend::automatic) noexcept;

/// Tests 1 ray against 4 AABBs simultaneously (SoA bounds). Returns 4-bit hit mask and entry t.
[[nodiscard]] uint32_t intersectRayAabb4(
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
    CpuBackend backend = CpuBackend::automatic) noexcept;

/// Tests 1 ray against 8 AABBs simultaneously (SoA bounds). Returns 8-bit hit mask and entry t.
[[nodiscard]] uint32_t intersectRayAabb8(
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
    CpuBackend backend = CpuBackend::automatic) noexcept;

} // namespace simd

} // namespace cyphys
