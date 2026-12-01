#include "cyphys/collision/BroadPhase.h"
#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/ConvexHullShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/SceneQueries.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/cook/BinaryCodec.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/cook/ConvexCooker.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] QueriesVisibilityRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

// Wavy grid in the XY plane (heights along Z): nx cells along X, ny cells along Y.
cyphys::cook::MeshInput makeGridMesh(int nx, int ny, float spacing) {
    cyphys::cook::MeshInput input;
    for (int x = 0; x <= nx; ++x) {
        for (int y = 0; y <= ny; ++y) {
            const float fx = static_cast<float>(x) * spacing;
            const float fy = static_cast<float>(y) * spacing;
            const float fz = 25.0f * std::sin(fy * 0.007f) * std::cos(fx * 0.007f);
            input.vertices.push_back({fx, fy, fz});
            input.uvs.push_back({static_cast<float>(y) / static_cast<float>(ny),
                                 static_cast<float>(x) / static_cast<float>(nx)});
        }
    }
    const int stride = ny + 1;
    for (int x = 0; x < nx; ++x) {
        for (int y = 0; y < ny; ++y) {
            const uint32_t i00 = static_cast<uint32_t>(x * stride + y);
            const uint32_t i10 = i00 + 1;
            const uint32_t i01 = i00 + static_cast<uint32_t>(stride);
            const uint32_t i11 = i01 + 1;
            input.indices.push_back(i00);
            input.indices.push_back(i01);
            input.indices.push_back(i10);
            input.triangleMaterialSlots.push_back(static_cast<uint16_t>((x + y) % 2));

            input.indices.push_back(i10);
            input.indices.push_back(i01);
            input.indices.push_back(i11);
            input.triangleMaterialSlots.push_back(static_cast<uint16_t>((x + y) % 2));
        }
    }
    return input;
}

} // namespace

int main() {
    // 1. Quickhull 3D exact volume & inertia on a 600x200x400 cm box with interior noise points
    std::vector<cyskalyr::Vec3> boxCloud;
    for (int sx : {-1, 1}) {
        for (int sy : {-1, 1}) {
            for (int sz : {-1, 1}) {
                boxCloud.push_back({sz * 300.0f, sx * 100.0f, sy * 200.0f});
            }
        }
    }
    // Add interior points that must be discarded by Quickhull
    boxCloud.push_back({0.0f, 0.0f, 0.0f});
    boxCloud.push_back({70.0f, 20.0f, -50.0f});
    boxCloud.push_back({-10.0f, -30.0f, 40.0f});

    auto hullRes = cyphys::cook::cookConvexHull(boxCloud);
    CHECK(hullRes.ok());
    if (hullRes.ok()) {
        const auto& hull = *hullRes.value;
        CHECK(hull.vertices().size() == 8);
        CHECK(cyskalyr::abs(hull.volume() - 4.8e7f) < 1e3f);
        CHECK(cyskalyr::length(hull.centerOfMass()) < 1e-2f);
        const auto mp = hull.computeMassProperties(1.0e-6f);
        // Box halfExtents (300,100,200), mass=48 => Iy = 48/12 * (600^2 + 400^2) = 2.08e6 kg.cm^2
        CHECK(cyskalyr::abs(mp.inertia.matrix.c1.y - 2.08e6f) < 1e2f);

        cyphys::LocalRayHit rh{};
        CHECK(hull.raycastLocal({0.0f, -500.0f, 0.0f}, {0.0f, 1.0f, 0.0f}, 1000.0f, rh));
        CHECK(cyskalyr::abs(rh.t - 400.0f) < 1e-2f);
        CHECK(cyskalyr::abs(rh.normal.y + 1.0f) < 1e-4f);
    }

    // 2. BVH4 & BVH8 SIMD raycast exact parity vs brute force & across all CPU SIMD backends
    auto gridInput = makeGridMesh(16, 16, 100.0f);
    auto meshRes = cyphys::cook::cookTriangleMesh(gridInput);
    CHECK(meshRes.ok());
    const auto& mesh = *meshRes.value;
    CHECK(!mesh.bvh8Nodes().empty());
    CHECK(!mesh.bvh4Nodes().empty());

    // Verify flat plane anti-ghost active edges: internal shared edge on flat quad must be INACTIVE
    cyphys::cook::MeshInput flatQuad;
    flatQuad.vertices = {{0, 0, 0}, {0, 100, 0}, {100, 0, 0}, {100, 100, 0}};
    flatQuad.indices = {0, 2, 1, 1, 2, 3};
    auto flatRes = cyphys::cook::cookTriangleMesh(flatQuad);
    CHECK(flatRes.ok());
    if (flatRes.ok()) {
        bool foundInactiveInternalEdge = false;
        for (const auto& t : flatRes.value->triangles()) {
            if (t.activeEdges != 0x7u) {
                foundInactiveInternalEdge = true;
            }
        }
        CHECK(foundInactiveInternalEdge);
    }

    const cyphys::CpuBackend backends[] = {
        cyphys::CpuBackend::scalar,
        cyphys::CpuBackend::sse2,
        cyphys::CpuBackend::avx2,
        cyphys::CpuBackend::avx512,
        cyphys::CpuBackend::neon,
    };

    for (int i = 0; i < 64; ++i) {
        const float ox = 50.0f + 100.0f * static_cast<float>((i * 11) % 15);
        const float oy = 50.0f + 100.0f * static_cast<float>((i * 7) % 15);
        const cyskalyr::Vec3 origin{ox, oy, 500.0f};
        const cyskalyr::Vec3 dir = cyskalyr::normalizeOr(cyskalyr::Vec3{0.03f * static_cast<float>((i % 3) - 1), 0.05f * static_cast<float>((i % 5) - 2), -1.0f}, cyskalyr::Vec3::zero(), 1e-6f);

        cyphys::LocalRayHit refHit{};
        const bool refOk = mesh.raycastBruteForceLocal(origin, dir, 2000.0f, refHit);
        CHECK(refOk);

        cyphys::LocalRayHit scalarBvh8{};
        const bool s8Ok = mesh.raycastLocal(origin, dir, 2000.0f, scalarBvh8, cyphys::CpuBackend::scalar);
        CHECK(s8Ok == refOk);
        CHECK(cyskalyr::abs(scalarBvh8.t - refHit.t) < 1e-3f);
        CHECK(scalarBvh8.subIndex == refHit.subIndex);

        for (auto backend : backends) {
            if (!cyphys::isBackendAvailable(backend)) continue;
            cyphys::LocalRayHit h8{}, h4{};
            CHECK(mesh.raycastLocal(origin, dir, 2000.0f, h8, backend) == refOk);
            CHECK(mesh.raycastBvh4Local(origin, dir, 2000.0f, h4, backend) == refOk);
            CHECK(std::bit_cast<uint32_t>(h8.t) == std::bit_cast<uint32_t>(scalarBvh8.t));
            CHECK(h8.subIndex == scalarBvh8.subIndex);
            CHECK(std::bit_cast<uint32_t>(h4.t) == std::bit_cast<uint32_t>(scalarBvh8.t));
        }
    }

    // 3. .cyphys binary codec round-trip (TriangleMesh + ConvexHull) + corruption detection
    std::vector<uint8_t> blob;
    CHECK(cyphys::cook::serializeShape(mesh, blob).ok());
    CHECK(!blob.empty());
    auto loadedRes = cyphys::cook::deserializeShape(blob);
    CHECK(loadedRes.ok());
    if (loadedRes.ok()) {
        cyphys::LocalRayHit hOrig{}, hLoad{};
        const cyskalyr::Vec3 ro{630.0f, 420.0f, 500.0f};
        const cyskalyr::Vec3 rd{0.0f, 0.0f, -1.0f};
        CHECK(mesh.raycastLocal(ro, rd, 2000.0f, hOrig));
        CHECK(loadedRes.value->raycastLocal(ro, rd, 2000.0f, hLoad));
        CHECK(std::bit_cast<uint32_t>(hOrig.t) == std::bit_cast<uint32_t>(hLoad.t));
    }
    blob[blob.size() / 2] ^= 0xFFu;
    CHECK(!cyphys::cook::deserializeShape(blob).ok());

    // 4. SceneQueries: Simple vs Complex vs Visibility + AlphaTest UV hook + ShapeCast + Overlap
    cyphys::SceneQueries scene;
    // Place a dual-shape body: Simple = large Box at Z=0..200, Complex/Visibility = flat quad at Z=0 with UV [0..1]
    auto simpleBox = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{200.0f, 200.0f, 200.0f});
    cyphys::cook::MeshInput visQuad;
    visQuad.vertices = {{-200.0f, -200.0f, 0.0f}, {-200.0f, 200.0f, 0.0f}, {200.0f, -200.0f, 0.0f}, {200.0f, 200.0f, 0.0f}};
    visQuad.uvs = {{0.0f, 0.0f}, {1.0f, 0.0f}, {0.0f, 1.0f}, {1.0f, 1.0f}};
    visQuad.indices = {0, 2, 1, 1, 2, 3};
    visQuad.triangleMaterialSlots = {7, 7};
    auto visMesh = cyphys::cook::cookTriangleMesh(visQuad).value;

    cyphys::QueryBodyEntry entry{};
    entry.bodyId = cyphys::BodyId{1, 1};
    entry.transform = cyskalyr::WorldRigidTransform{{-2.5e7, 1.0e7, 0.0}, cyskalyr::Quat::identity()};
    entry.layer = cyphys::BroadPhaseLayer::Static;
    entry.filter = {cyphys::CollisionChannel::WorldStatic, cyphys::kAllChannelsMask, 0};
    entry.simpleShape = simpleBox;
    entry.complexShape = visMesh;
    entry.visibilityShape = visMesh;
    scene.upsertBody(entry);

    const cyskalyr::DVec3 rayOrigin{-2.5e7, 1.0e7, 1000.0};
    const cyskalyr::Vec3 rayDown{0.0f, 0.0f, -1.0f};

    // Simple query hits top of box at Z=200 (distance = 800)
    cyphys::QueryFilter qSimple{};
    qSimple.complexity = cyphys::QueryComplexity::Simple;
    cyphys::RaycastHit hitSimple{};
    CHECK(scene.raycast(rayOrigin, rayDown, 2000.0f, qSimple, hitSimple));
    CHECK(cyskalyr::abs(hitSimple.distance - 800.0f) < 1e-2f);

    // Complex query hits quad at Z=0 (distance = 1000)
    cyphys::QueryFilter qComplex{};
    qComplex.complexity = cyphys::QueryComplexity::Complex;
    cyphys::RaycastHit hitComplex{};
    CHECK(scene.raycast(rayOrigin, rayDown, 2000.0f, qComplex, hitComplex));
    CHECK(cyskalyr::abs(hitComplex.distance - 1000.0f) < 1e-2f);
    CHECK(hitComplex.materialSlotId == 7);

    // Visibility query with AlphaTest rejecting center UV (0.5, 0.5) must miss; accepting passes!
    cyphys::QueryFilter qVis{};
    qVis.complexity = cyphys::QueryComplexity::Visibility;
    qVis.alphaTest = [](cyphys::BodyId, uint32_t, uint16_t matSlot, float u, float v) {
        return matSlot == 7 && (std::fabs(u - 0.5f) > 0.2f || std::fabs(v - 0.5f) > 0.2f);
    };
    cyphys::RaycastHit hitVis{};
    CHECK(!scene.raycast(rayOrigin, rayDown, 2000.0f, qVis, hitVis)); // center is alpha-clipped!
    CHECK(scene.raycast(rayOrigin + cyskalyr::DVec3{150.0, 150.0, 0.0}, rayDown, 2000.0f, qVis, hitVis)); // corner passes!

    // ShapeCast (sphere radius 50 swept downward toward Simple box top at Z=200 => stops at center Z=250, frac=750/2000)
    cyphys::SphereShape castSphere(50.0f);
    cyphys::ShapeCastHit castHit{};
    CHECK(scene.shapeCast(castSphere, {rayOrigin, cyskalyr::Quat::identity()}, rayDown, 2000.0f, qSimple, castHit));
    CHECK(cyskalyr::abs(castHit.fraction * 2000.0f - 750.0f) < 2.0f);

    // Overlap query
    std::vector<cyphys::OverlapHit> overlaps;
    scene.overlap(castSphere, {entry.transform.translation + cyskalyr::DVec3{0.0, 0.0, 220.0}, cyskalyr::Quat::identity()}, qSimple, overlaps);
    CHECK(overlaps.size() == 1 && overlaps[0].bodyId == entry.bodyId);

    // 5. HeightField raycast
    cyphys::HeightFieldShape hf(4, 4, 100.0f, 100.0f, std::vector<float>(16, 150.0f));
    cyphys::LocalRayHit hfHit{};
    CHECK(hf.raycastLocal({150.0f, 150.0f, 500.0f}, {0.0f, 0.0f, -1.0f}, 1000.0f, hfHit));
    CHECK(cyskalyr::abs(hfHit.t - 350.0f) < 1e-2f);

    if (gFailures == 0) {
        std::cout << "[PASS] QueriesVisibilityRegression\n";
        return 0;
    }
    return 1;
}
