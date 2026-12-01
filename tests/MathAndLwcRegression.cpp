#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/core/Cpu.h"
#include "cyphys/dynamics/InertiaTensor.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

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

    // 5. Mesh box queries find the same triangles, in the same order, on every instruction set: Cyphys' AVX2
    //    8-box overlap kernel where AVX2 runs, cyskalyr::overlapAabbs elsewhere (scalar requested here).
    {
        cyphys::cook::MeshInput in;
        constexpr int n = 24;
        for (int y = 0; y <= n; ++y) {
            for (int x = 0; x <= n; ++x) {
                const float h = static_cast<float>(((x * 37 + y * 11) % 23) - 11) * 3.0f;
                in.vertices.push_back({static_cast<float>(x) * 50.0f, static_cast<float>(y) * 50.0f, h});
            }
        }
        for (int y = 0; y < n; ++y) {
            for (int x = 0; x < n; ++x) {
                const uint32_t a = static_cast<uint32_t>(y * (n + 1) + x), b = a + 1;
                const uint32_t c = a + static_cast<uint32_t>(n + 1), d = c + 1;
                in.indices.insert(in.indices.end(), {a, c, b, b, c, d});
            }
        }
        const auto mesh = cyphys::cook::cookTriangleMesh(in).value;
        CHECK(mesh != nullptr);
        uint32_t seed = 12345u;
        auto next = [&seed](float lo, float hi) {
            seed = seed * 1664525u + 1013904223u;
            return lo + (hi - lo) * static_cast<float>(seed >> 8) * (1.0f / 16777216.0f);
        };
        for (int k = 0; mesh && k < 400; ++k) {
            // Some boxes end exactly on vertex coordinates (touching boxes overlap on both paths).
            const float cx = (k % 3 == 0) ? 50.0f * static_cast<float>(k % n) : next(0.0f, n * 50.0f);
            const float cy = next(0.0f, n * 50.0f);
            const float h = (k % 3 == 0) ? 50.0f : next(5.0f, 200.0f);
            const cyskalyr::Aabb box{{cx - h, cy - h, -40.0f}, {cx + h, cy + h, 40.0f}};
            std::vector<uint32_t> ref;
            mesh->queryAabbLocal(box, [&](uint32_t t) { ref.push_back(t); }, cyphys::CpuBackend::scalar);
            for (auto backend : {cyphys::CpuBackend::sse2, cyphys::CpuBackend::avx2, cyphys::CpuBackend::avx512,
                                 cyphys::CpuBackend::neon}) {
                if (!cyphys::isBackendAvailable(backend)) continue;
                std::vector<uint32_t> got;
                mesh->queryAabbLocal(box, [&](uint32_t t) { got.push_back(t); }, backend);
                CHECK(got == ref);
            }
        }
    }

    if (gFailures == 0) {
        std::cout << "[PASS] MathAndLwcRegression\n";
        return 0;
    }
    return 1;
}
