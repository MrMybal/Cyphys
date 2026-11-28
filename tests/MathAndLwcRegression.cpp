#include "cyphys/core/Cpu.h"
#include "cyphys/math/Bounds.h"
#include "cyphys/math/DeterminismMath.h"
#include "cyphys/math/Lwc.h"
#include "cyphys/math/Quat.h"
#include "cyphys/math/Vectors.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] MathAndLwcRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

} // namespace

int main() {
    // 1. Safe math: zero NaN on degenerate divisions / normalizations
    CHECK(cyphys::Vec3::zero().normalized().isFinite());
    CHECK(cyphys::Vec3::zero().normalized() == cyphys::Vec3::zero());
    volatile float zeroF = 0.0f;
    CHECK(cyphys::math::isFinite(cyphys::math::safeDiv(1.0f, static_cast<float>(zeroF))));
    CHECK(cyphys::math::isFinite(cyphys::math::safeSqrt(-10.0f)));
    CHECK(cyphys::math::isFinite(cyphys::math::safeAcos(2.5f)));
    CHECK((cyphys::Quat{0, 0, 0, 0}.normalized().w == 1.0f));

    // 2. Quaternion rotation, mat3 round-trip, swing-twist decomposition
    const cyphys::Quat q = cyphys::Quat::fromAxisAngle({1.0f, 2.0f, 3.0f}, 1.234f);
    const cyphys::Mat3 m = q.toMat3();
    const cyphys::Quat qBack = cyphys::Quat::fromMat3(m);
    CHECK(cyphys::math::abs(q.dot(qBack)) > 0.99999f);

    const cyphys::Vec3 v{3.0f, -4.0f, 5.0f};
    const cyphys::Vec3 r1 = q.rotate(v);
    const cyphys::Vec3 r2 = m * v;
    CHECK((r1 - r2).length() < 1e-5f);
    CHECK((q.rotateInv(r1) - v).length() < 1e-5f);

    cyphys::Quat swing, twist;
    q.swingTwistDecomposition(cyphys::Vec3::unitY(), swing, twist);
    const cyphys::Quat reconstructed = (swing * twist).normalized();
    CHECK(cyphys::math::abs(q.dot(reconstructed)) > 0.99999f);

    // 3. Inertia tensors
    const auto iSphere = cyphys::InertiaTensor::sphere(10.0f, 2.0f);
    CHECK(cyphys::math::abs(iSphere.matrix.c0.x - 16.0f) < 1e-4f);
    const auto iBox = cyphys::InertiaTensor::box(12.0f, {1.0f, 2.0f, 3.0f});
    // sx=2, sy=4, sz=6 -> Ix = 1*(16+36)=52
    CHECK(cyphys::math::abs(iBox.matrix.c0.x - 52.0f) < 1e-4f);

    // 4. LWC at 10^8 km (= 10^11 meters): sub-millimeter precision inside IslandFrame
    // IEEE-754 double ULP at 1e11 m is ~0.015 mm, so IslandFrame preserves sub-0.05 mm accuracy.
    const cyphys::WorldPos deepSpace{1.0e11, -5.0e10, 2.5e11};
    const cyphys::WorldPos bodyA = deepSpace + cyphys::Vec3d{0.125, -0.250, 0.500};
    const cyphys::WorldPos bodyB = deepSpace + cyphys::Vec3d{0.1255, -0.250, 0.500}; // 0.5 mm away!
    const cyphys::IslandFrame frame{deepSpace};
    const cyphys::Vec3 locA = frame.toLocal(bodyA);
    const cyphys::Vec3 locB = frame.toLocal(bodyB);
    const float distMm = (locB - locA).length() * 1000.0f;
    CHECK(cyphys::math::abs(distMm - 0.5f) < 0.05f);

    // SectorCoord preserves sub-nanometer precision at 10^8 km (and beyond).
    const cyphys::SectorCoord secA{24414062, -12207031, 61035156, {0.125, -0.250, 0.500}};
    const cyphys::SectorCoord secB{24414062, -12207031, 61035156, {0.1255, -0.250, 0.500}};
    const cyphys::Vec3d delta = secA.deltaTo(secB);
    CHECK(cyphys::math::abs(delta.x - 0.0005) < 1e-12);

    // 5. Strict bit-exact SIMD vs Scalar parity across all available backends
    constexpr size_t kCount = 1031; // non-multiple of 8/16 to test tails
    std::vector<float> a(kCount), b(kCount), refOut(kCount), testOut(kCount);
    for (size_t i = 0; i < kCount; ++i) {
        a[i] = static_cast<float>((static_cast<int>(i * 37 % 200) - 100)) * 0.125f;
        b[i] = static_cast<float>((static_cast<int>(i * 53 % 200) - 100)) * 0.0625f;
    }

    cyphys::simd::mulAddFloat(refOut.data(), a.data(), b.data(), 0.75f, kCount, cyphys::CpuBackend::scalar);
    const float refDot = cyphys::simd::dotFloat(a.data(), b.data(), kCount, cyphys::CpuBackend::scalar);

    const float rayOrigin[3] = {0.0f, 0.0f, -5.0f};
    const float rayInvDir[3] = {1.0f / 0.1f, 1.0f / -0.05f, 1.0f / 1.0f};
    const float minX[8] = {-1, 2, -2, 0.2f, -1, 5, -0.5f, 0.1f};
    const float minY[8] = {-1, -1, -2, -1, 2, -1, -0.5f, -0.5f};
    const float minZ[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    const float maxX[8] = {1, 3, 2, 1.5f, 1, 6, 1.5f, 2.0f};
    const float maxY[8] = {1, 1, 2, 1, 3, 1, 0.5f, 0.5f};
    const float maxZ[8] = {2, 3, 4, 5, 6, 7, 8, 9};
    float refT4[4] = {}, refT8[8] = {};
    const uint32_t refMask4 = cyphys::simd::intersectRayAabb4(
        rayOrigin, rayInvDir, 20.0f, minX, minY, minZ, maxX, maxY, maxZ, refT4, cyphys::CpuBackend::scalar);
    const uint32_t refMask8 = cyphys::simd::intersectRayAabb8(
        rayOrigin, rayInvDir, 20.0f, minX, minY, minZ, maxX, maxY, maxZ, refT8, cyphys::CpuBackend::scalar);

    const cyphys::CpuBackend backends[] = {
        cyphys::CpuBackend::sse2,
        cyphys::CpuBackend::avx2,
        cyphys::CpuBackend::avx512,
        cyphys::CpuBackend::neon,
    };

    for (auto backend : backends) {
        if (!cyphys::isBackendAvailable(backend)) {
            continue;
        }
        cyphys::simd::mulAddFloat(testOut.data(), a.data(), b.data(), 0.75f, kCount, backend);
        for (size_t i = 0; i < kCount; ++i) {
            CHECK(std::bit_cast<uint32_t>(testOut[i]) == std::bit_cast<uint32_t>(refOut[i]));
        }
        const float testDot = cyphys::simd::dotFloat(a.data(), b.data(), kCount, backend);
        CHECK(std::bit_cast<uint32_t>(testDot) == std::bit_cast<uint32_t>(refDot));

        float testT4[4] = {}, testT8[8] = {};
        const uint32_t m4 = cyphys::simd::intersectRayAabb4(
            rayOrigin, rayInvDir, 20.0f, minX, minY, minZ, maxX, maxY, maxZ, testT4, backend);
        const uint32_t m8 = cyphys::simd::intersectRayAabb8(
            rayOrigin, rayInvDir, 20.0f, minX, minY, minZ, maxX, maxY, maxZ, testT8, backend);
        CHECK(m4 == refMask4);
        CHECK(m8 == refMask8);
        for (int i = 0; i < 4; ++i) {
            if ((m4 & (1u << i)) != 0) {
                CHECK(std::bit_cast<uint32_t>(testT4[i]) == std::bit_cast<uint32_t>(refT4[i]));
            }
        }
        for (int i = 0; i < 8; ++i) {
            if ((m8 & (1u << i)) != 0) {
                CHECK(std::bit_cast<uint32_t>(testT8[i]) == std::bit_cast<uint32_t>(refT8[i]));
            }
        }
    }

    if (gFailures == 0) {
        std::cout << "[PASS] MathAndLwcRegression\n";
        return 0;
    }
    return 1;
}
