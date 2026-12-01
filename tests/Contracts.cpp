#include "cyphys/core/Cpu.h"
#include "cyphys/core/FrameAllocator.h"
#include "cyphys/core/Hash.h"
#include "cyphys/core/JobSystem.h"
#include "cyphys/core/Status.h"
#include "cyphys/core/Types.h"
#include "cyphys/core/Version.h"

#include <atomic>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] Contracts.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

} // namespace

int main() {
    // 1. Version & handle ABI contracts
    CHECK(std::strcmp(cyphys::versionString(), "0.2.0") == 0);
    CHECK(sizeof(cyphys::BodyId) == 8);
    CHECK(sizeof(cyphys::ShapeId) == 8);
    CHECK(sizeof(cyphys::ConstraintId) == 8);
    CHECK(sizeof(cyphys::GridId) == 8);

    cyphys::BodyId invalid = cyphys::BodyId::invalid();
    CHECK(!invalid.valid());
    cyphys::BodyId b1{42, 1};
    cyphys::BodyId b2{42, 2};
    CHECK(b1.valid());
    CHECK(b1 != b2);
    CHECK(b1 < b2);
    CHECK(cyphys::BodyId::fromPacked(b1.packed()) == b1);

    // 2. CPU detection & dispatch contracts
    const auto features = cyphys::detectCpuFeatures();
    CHECK(features.architecture != cyphys::Architecture::unknown);
    CHECK(cyphys::isBackendAvailable(cyphys::CpuBackend::scalar));
    const auto resolved = cyphys::resolveBackend(cyphys::CpuBackend::automatic);
    CHECK(cyphys::isBackendAvailable(resolved));
    CHECK(cyphys::backendName(resolved) != nullptr);

    // 3. Deterministic hash canonicalization of -0.0
    cyphys::Hasher64 hPos;
    hPos.writeFloat(0.0f);
    hPos.writeDouble(0.0);
    cyphys::Hasher64 hNeg;
    hNeg.writeFloat(-0.0f);
    hNeg.writeDouble(-0.0);
    CHECK(hPos.finish() == hNeg.finish());

    // 4. FrameAllocator 64-byte alignment & reset
    cyphys::FrameAllocator alloc(4096);
    void* p1 = alloc.allocate(13, 64);
    void* p2 = alloc.allocate(29, 64);
    CHECK(p1 != nullptr && p2 != nullptr);
    CHECK((reinterpret_cast<uintptr_t>(p1) % 64) == 0);
    CHECK((reinterpret_cast<uintptr_t>(p2) % 64) == 0);
    CHECK(alloc.usedBytes() > 0);
    const size_t marker = alloc.saveMarker();
    void* p3 = alloc.allocate(128, 64);
    CHECK(p3 != nullptr);
    alloc.restoreMarker(marker);
    CHECK(alloc.usedBytes() == marker);
    alloc.reset();
    CHECK(alloc.usedBytes() == 0);
    CHECK(alloc.allocate(8192, 64) == nullptr);

    // 5. WorkStealingJobSystem stress test (data-race free, deterministic sum)
    cyphys::WorkStealingJobSystem pool(4);
    CHECK(pool.workerCount() == 4);
    constexpr size_t kN = 100000;
    std::vector<uint32_t> data(kN, 0);
    for (int iter = 0; iter < 10; ++iter) {
        pool.parallelFor(kN, 128, [&](size_t begin, size_t end, size_t) {
            for (size_t i = begin; i < end; ++i) {
                data[i] += static_cast<uint32_t>(i % 17 + 1);
            }
        });
    }
    bool allMatch = true;
    for (size_t i = 0; i < kN; ++i) {
        if (data[i] != 10u * static_cast<uint32_t>(i % 17 + 1)) {
            allMatch = false;
            break;
        }
    }
    CHECK(allMatch);

    if (gFailures == 0) {
        std::cout << "[PASS] Contracts (resolved SIMD: " << cyphys::backendName(resolved) << ")\n";
        return 0;
    }
    return 1;
}
