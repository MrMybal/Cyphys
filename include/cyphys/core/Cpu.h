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

} // namespace cyphys
