#include "cyphys/core/Cpu.h"
#include "cyphys/dynamics/InertiaTensor.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>
#include "math/DeterminismMath.h"

#include <cyskalyr/linear/Mat3.h>
#include <cyskalyr/linear/Quat.h>
#include <cyskalyr/linear/Vec3.h>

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
    CHECK(cyskalyr::isFinite(cyskalyr::normalizeOr(cyskalyr::Vec3::zero(), cyskalyr::Vec3::zero(), 1e-6f)));
    CHECK(cyskalyr::normalizeOr(cyskalyr::Vec3::zero(), cyskalyr::Vec3::zero(), 1e-6f) == cyskalyr::Vec3::zero());
    volatile float zeroF = 0.0f;
    CHECK(cyskalyr::isFinite(cyphys::math::safeDiv(1.0f, static_cast<float>(zeroF))));
    CHECK(cyskalyr::isFinite(cyphys::math::safeSqrt(-10.0f)));
    CHECK(cyskalyr::isFinite(cyphys::math::safeAcos(2.5f)));
    CHECK((cyskalyr::normalizeOr(cyskalyr::Quat{0, 0, 0, 0}, cyskalyr::Quat::identity(), 1e-6f).w == 1.0f));

    // 2. Quaternion rotation, mat3 round-trip, swing-twist decomposition
    const cyskalyr::Quat q = cyskalyr::Quat::fromAxisAngle(cyskalyr::normalize(cyskalyr::Vec3{3.0f, 1.0f, 2.0f}), 1.234f);
    const cyskalyr::Mat3 m = cyskalyr::Mat3::fromQuat(q);
    const cyskalyr::Quat qBack = cyskalyr::normalizeOr(cyskalyr::toQuat(m), cyskalyr::Quat::identity(), 1e-6f);
    CHECK(cyskalyr::abs(cyskalyr::dot(q, qBack)) > 0.99999f);

    const cyskalyr::Vec3 v{5.0f, 3.0f, -4.0f};
    const cyskalyr::Vec3 r1 = cyskalyr::rotate(q, v);
    const cyskalyr::Vec3 r2 = m * v;
    CHECK(cyskalyr::length(r1 - r2) < 1e-5f);
    CHECK(cyskalyr::length(cyskalyr::inverseRotate(q, r1) - v) < 1e-5f);

    const cyskalyr::SwingTwist parts = cyskalyr::swingTwist(q, cyskalyr::Vec3::unitZ());
    const cyskalyr::Quat reconstructed = cyskalyr::normalizeOr(parts.swing * parts.twist, cyskalyr::Quat::identity(), 1e-6f);
    CHECK(cyskalyr::abs(cyskalyr::dot(q, reconstructed)) > 0.99999f);

    // 3. Inertia tensors (kg.cm^2)
    const auto iSphere = cyphys::InertiaTensor::sphere(10.0f, 200.0f);
    CHECK(cyskalyr::abs(iSphere.matrix.c0.x - 160000.0f) < 1.0f);
    const auto iBox = cyphys::InertiaTensor::box(12.0f, {300.0f, 100.0f, 200.0f});
    // sx=600, sy=200, sz=400 -> Iy = 1*(600^2+400^2) = 520000
    CHECK(cyskalyr::abs(iBox.matrix.c1.y - 520000.0f) < 1.0f);

    // 4. LWC at 10^8 km (= 10^13 cm): sub-millimeter precision relative to an island origin
    // IEEE-754 double ULP at 1e13 cm is ~0.02 mm, so the island-relative f32 frame preserves sub-0.05 mm accuracy.
    const cyskalyr::DVec3 deepSpace{2.5e13, 1.0e13, -5.0e12};
    const cyskalyr::DVec3 bodyA = deepSpace + cyskalyr::DVec3{50.0, 12.5, -25.0};
    const cyskalyr::DVec3 bodyB = deepSpace + cyskalyr::DVec3{50.0, 12.55, -25.0}; // 0.5 mm away!
    const cyskalyr::DVec3 islandOrigin = deepSpace;
    const cyskalyr::Vec3 locA = cyskalyr::toCameraRelative(bodyA, islandOrigin);
    const cyskalyr::Vec3 locB = cyskalyr::toCameraRelative(bodyB, islandOrigin);
    const float distMm = cyskalyr::length(locB - locA) * 10.0f;
    CHECK(cyskalyr::abs(distMm - 0.5f) < 0.05f);

    // 5. Strict bit-exact SIMD vs Scalar parity across all available backends
    constexpr size_t kCount = 1031; // non-multiple of 8/16 to test tails
    std::vector<float> a(kCount), b(kCount), refOut(kCount), testOut(kCount);
    for (size_t i = 0; i < kCount; ++i) {
        a[i] = static_cast<float>((static_cast<int>(i * 37 % 200) - 100)) * 0.125f;
        b[i] = static_cast<float>((static_cast<int>(i * 53 % 200) - 100)) * 0.0625f;
    }

    cyphys::simd::mulAddFloat(refOut.data(), a.data(), b.data(), 0.75f, kCount, cyphys::CpuBackend::scalar);
    const float refDot = cyphys::simd::dotFloat(a.data(), b.data(), kCount, cyphys::CpuBackend::scalar);

    const float rayOrigin[3] = {-500.0f, 0.0f, 0.0f};
    const float rayInvDir[3] = {1.0f / 1.0f, 1.0f / 0.1f, 1.0f / -0.05f};
    const float minX[8] = {0, 100, 200, 300, 400, 500, 600, 700};
    const float minY[8] = {-100, 200, -200, 20, -100, 500, -50, 10};
    const float minZ[8] = {-100, -100, -200, -100, 200, -100, -50, -50};
    const float maxX[8] = {200, 300, 400, 500, 600, 700, 800, 900};
    const float maxY[8] = {100, 300, 200, 150, 100, 600, 150, 200};
    const float maxZ[8] = {100, 100, 200, 100, 300, 100, 50, 50};
    float refT4[4] = {}, refT8[8] = {};
    const uint32_t refMask4 = cyphys::simd::intersectRayAabb4(
        rayOrigin, rayInvDir, 2000.0f, minX, minY, minZ, maxX, maxY, maxZ, refT4, cyphys::CpuBackend::scalar);
    const uint32_t refMask8 = cyphys::simd::intersectRayAabb8(
        rayOrigin, rayInvDir, 2000.0f, minX, minY, minZ, maxX, maxY, maxZ, refT8, cyphys::CpuBackend::scalar);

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
            rayOrigin, rayInvDir, 2000.0f, minX, minY, minZ, maxX, maxY, maxZ, testT4, backend);
        const uint32_t m8 = cyphys::simd::intersectRayAabb8(
            rayOrigin, rayInvDir, 2000.0f, minX, minY, minZ, maxX, maxY, maxZ, testT8, backend);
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
