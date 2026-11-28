#include "cyphys/core/Cpu.h"

#include <cstdint>

#if defined(_MSC_VER) && (defined(_M_IX86) || defined(_M_X64))
#include <immintrin.h>
#include <intrin.h>
#elif (defined(__i386__) || defined(__x86_64__)) && (defined(__GNUC__) || defined(__clang__))
#include <cpuid.h>
#endif

namespace cyphys {

namespace {

#if defined(_M_X64) || defined(__x86_64__) || defined(_M_IX86) || defined(__i386__)
void queryCpuid(uint32_t leaf, uint32_t subleaf, uint32_t out[4]) noexcept {
#if defined(_MSC_VER)
    int regs[4] = {0, 0, 0, 0};
    __cpuidex(regs, static_cast<int>(leaf), static_cast<int>(subleaf));
    out[0] = static_cast<uint32_t>(regs[0]);
    out[1] = static_cast<uint32_t>(regs[1]);
    out[2] = static_cast<uint32_t>(regs[2]);
    out[3] = static_cast<uint32_t>(regs[3]);
#else
    __cpuid_count(leaf, subleaf, out[0], out[1], out[2], out[3]);
#endif
}

uint64_t queryXcr0() noexcept {
#if defined(_MSC_VER)
    return _xgetbv(0);
#elif defined(__GNUC__) || defined(__clang__)
    uint32_t eax = 0;
    uint32_t edx = 0;
    __asm__ __volatile__("xgetbv" : "=a"(eax), "=d"(edx) : "c"(0));
    return (static_cast<uint64_t>(edx) << 32) | eax;
#else
    return 0;
#endif
}
#endif

} // namespace

CpuFeatures detectCpuFeatures() noexcept {
    static const CpuFeatures cached = []() noexcept {
        CpuFeatures f{};
#if defined(_M_X64) || defined(__x86_64__)
        f.architecture = Architecture::x64;
#elif defined(_M_IX86) || defined(__i386__)
        f.architecture = Architecture::x86;
#elif defined(_M_ARM64) || defined(__aarch64__)
        f.architecture = Architecture::arm64;
        f.neon = true;
#elif defined(_M_ARM) || defined(__arm__)
        f.architecture = Architecture::arm32;
#if defined(__ARM_NEON) || defined(__ARM_NEON__)
        f.neon = true;
#endif
#else
        f.architecture = Architecture::unknown;
#endif

#if defined(_M_X64) || defined(__x86_64__) || defined(_M_IX86) || defined(__i386__)
        uint32_t info0[4] = {};
        queryCpuid(0, 0, info0);
        const uint32_t maxLeaf = info0[0];

        if (maxLeaf >= 1) {
            uint32_t info1[4] = {};
            queryCpuid(1, 0, info1);
            f.sse2 = (info1[3] & (1u << 26)) != 0;
            const bool osXsave = (info1[2] & (1u << 27)) != 0;
            const bool avx = (info1[2] & (1u << 28)) != 0;

            if (osXsave && avx && maxLeaf >= 7) {
                const uint64_t xcr0 = queryXcr0();
                const bool osAvx = (xcr0 & 0x6ull) == 0x6ull;
                const bool osAvx512 = (xcr0 & 0xE6ull) == 0xE6ull;

                uint32_t info7[4] = {};
                queryCpuid(7, 0, info7);
                if (osAvx) {
                    f.avx2 = (info7[1] & (1u << 5)) != 0;
                }
                if (osAvx512) {
                    const bool avx512f = (info7[1] & (1u << 16)) != 0;
                    const bool avx512dq = (info7[1] & (1u << 17)) != 0;
                    const bool avx512cd = (info7[1] & (1u << 28)) != 0;
                    const bool avx512bw = (info7[1] & (1u << 30)) != 0;
                    const bool avx512vl = (info7[1] & (1u << 31)) != 0;
                    f.avx512 = avx512f && avx512dq && avx512cd && avx512bw && avx512vl;
                }
            }
        }
#endif
        return f;
    }();
    return cached;
}

CompiledBackends compiledBackends() noexcept {
    CompiledBackends cb{};
#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
    cb.sse2 = true;
#endif
#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
    cb.avx2 = true;
#endif
#if defined(CYPHYS_HAS_AVX512) && CYPHYS_HAS_AVX512
    cb.avx512 = true;
#endif
#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
    cb.neon = true;
#endif
#if defined(CYPHYS_HAS_SVE) && CYPHYS_HAS_SVE
    cb.sve = true;
#endif
    return cb;
}

bool isBackendAvailable(CpuBackend backend) noexcept {
    const CpuFeatures hw = detectCpuFeatures();
    const CompiledBackends cb = compiledBackends();
    switch (backend) {
    case CpuBackend::automatic:
    case CpuBackend::scalar:
        return true;
    case CpuBackend::sse2:
        return cb.sse2 && hw.sse2;
    case CpuBackend::avx2:
        return cb.avx2 && hw.avx2;
    case CpuBackend::avx512:
        return cb.avx512 && hw.avx512;
    case CpuBackend::neon:
        return cb.neon && hw.neon;
    case CpuBackend::sve:
        return cb.sve && hw.sve;
    }
    return false;
}

CpuBackend resolveBackend(CpuBackend requested) noexcept {
    if (requested == CpuBackend::automatic) {
        if (isBackendAvailable(CpuBackend::avx512)) {
            return CpuBackend::avx512;
        }
        if (isBackendAvailable(CpuBackend::avx2)) {
            return CpuBackend::avx2;
        }
        if (isBackendAvailable(CpuBackend::sse2)) {
            return CpuBackend::sse2;
        }
        if (isBackendAvailable(CpuBackend::sve)) {
            return CpuBackend::sve;
        }
        if (isBackendAvailable(CpuBackend::neon)) {
            return CpuBackend::neon;
        }
        return CpuBackend::scalar;
    }
    if (isBackendAvailable(requested)) {
        return requested;
    }
    return CpuBackend::scalar;
}

const char* backendName(CpuBackend backend) noexcept {
    switch (backend) {
    case CpuBackend::automatic: return "automatic";
    case CpuBackend::scalar: return "scalar";
    case CpuBackend::sse2: return "sse2";
    case CpuBackend::avx2: return "avx2";
    case CpuBackend::avx512: return "avx512";
    case CpuBackend::neon: return "neon";
    case CpuBackend::sve: return "sve";
    }
    return "unknown";
}

} // namespace cyphys
