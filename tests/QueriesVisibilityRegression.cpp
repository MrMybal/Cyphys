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

cyphys::cook::MeshInput makeGridMesh(int nx, int nz, float spacing) {
    cyphys::cook::MeshInput input;
    for (int z = 0; z <= nz; ++z) {
        for (int x = 0; x <= nx; ++x) {
            const float fx = static_cast<float>(x) * spacing;
            const float fz = static_cast<float>(z) * spacing;
            const float fy = 0.25f * std::sin(fx * 0.7f) * std::cos(fz * 0.7f);
            input.vertices.push_back({fx, fy, fz});
            input.uvs.push_back({static_cast<float>(x) / static_cast<float>(nx),
                                 static_cast<float>(z) / static_cast<float>(nz)});
        }
    }
    const int stride = nx + 1;
    for (int z = 0; z < nz; ++z) {
        for (int x = 0; x < nx; ++x) {
            const uint32_t i00 = static_cast<uint32_t>(z * stride + x);
            const uint32_t i10 = i00 + 1;
            const uint32_t i01 = i00 + static_cast<uint32_t>(stride);
            const uint32_t i11 = i01 + 1;
            input.indices.push_back(i00);
            input.indices.push_back(i01);
            input.indices.push_back(i10);
            input.triangleMaterialSlots.push_back(static_cast<uint16_t>((x + z) % 2));

            input.indices.push_back(i10);
            input.indices.push_back(i01);
            input.indices.push_back(i11);
            input.triangleMaterialSlots.push_back(static_cast<uint16_t>((x + z) % 2));
        }
    }
    return input;
}

} // namespace

int main() {
    // 1. Quickhull 3D exact volume & inertia on a 2x4x6 box with interior noise points
    std::vector<cyphys::Vec3> boxCloud;
    for (int sx : {-1, 1}) {
        for (int sy : {-1, 1}) {
            for (int sz : {-1, 1}) {
                boxCloud.push_back({sx * 1.0f, sy * 2.0f, sz * 3.0f});
            }
        }
    }
    // Add interior points that must be discarded by Quickhull
    boxCloud.push_back({0.0f, 0.0f, 0.0f});
    boxCloud.push_back({0.2f, -0.5f, 0.7f});
    boxCloud.push_back({-0.3f, 0.4f, -0.1f});

    auto hullRes = cyphys::cook::cookConvexHull(boxCloud);
    CHECK(hullRes.ok());
    if (hullRes.ok()) {
        const auto& hull = *hullRes.value;
        CHECK(hull.vertices().size() == 8);
        CHECK(cyphys::math::abs(hull.volume() - 48.0f) < 1e-3f);
        CHECK(hull.centerOfMass().length() < 1e-4f);
        const auto mp = hull.computeMassProperties(1.0f);
        // Box halfExtents (1,2,3), mass=48 => Ix = 48/12 * (16+36) = 208
        CHECK(cyphys::math::abs(mp.inertia.matrix.c0.x - 208.0f) < 1e-2f);

        cyphys::LocalRayHit rh{};
        CHECK(hull.raycastLocal({-5.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, 10.0f, rh));
        CHECK(cyphys::math::abs(rh.t - 4.0f) < 1e-4f);
        CHECK(cyphys::math::abs(rh.normal.x + 1.0f) < 1e-4f);
    }

    // 2. BVH4 & BVH8 SIMD raycast exact parity vs brute force & across all CPU SIMD backends
    auto gridInput = makeGridMesh(16, 16, 1.0f);
    auto meshRes = cyphys::cook::cookTriangleMesh(gridInput);
    CHECK(meshRes.ok());
    const auto& mesh = *meshRes.value;
    CHECK(!mesh.bvh8Nodes().empty());
    CHECK(!mesh.bvh4Nodes().empty());

    // Verify flat plane anti-ghost active edges: internal shared edge on flat quad must be INACTIVE
    cyphys::cook::MeshInput flatQuad;
    flatQuad.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}, {1, 0, 1}};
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
        const float ox = 0.5f + static_cast<float>((i * 7) % 15);
        const float oz = 0.5f + static_cast<float>((i * 11) % 15);
        const cyphys::Vec3 origin{ox, 5.0f, oz};
        const cyphys::Vec3 dir = cyphys::Vec3{0.05f * static_cast<float>((i % 5) - 2), -1.0f, 0.03f * static_cast<float>((i % 3) - 1)}.normalized();

        cyphys::LocalRayHit refHit{};
        const bool refOk = mesh.raycastBruteForceLocal(origin, dir, 20.0f, refHit);
        CHECK(refOk);

        cyphys::LocalRayHit scalarBvh8{};
        const bool s8Ok = mesh.raycastLocal(origin, dir, 20.0f, scalarBvh8, cyphys::CpuBackend::scalar);
        CHECK(s8Ok == refOk);
        CHECK(cyphys::math::abs(scalarBvh8.t - refHit.t) < 1e-5f);
        CHECK(scalarBvh8.subIndex == refHit.subIndex);

        for (auto backend : backends) {
            if (!cyphys::isBackendAvailable(backend)) continue;
            cyphys::LocalRayHit h8{}, h4{};
            CHECK(mesh.raycastLocal(origin, dir, 20.0f, h8, backend) == refOk);
            CHECK(mesh.raycastBvh4Local(origin, dir, 20.0f, h4, backend) == refOk);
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
        const cyphys::Vec3 ro{4.2f, 5.0f, 6.3f};
        const cyphys::Vec3 rd{0.0f, -1.0f, 0.0f};
        CHECK(mesh.raycastLocal(ro, rd, 20.0f, hOrig));
        CHECK(loadedRes.value->raycastLocal(ro, rd, 20.0f, hLoad));
        CHECK(std::bit_cast<uint32_t>(hOrig.t) == std::bit_cast<uint32_t>(hLoad.t));
    }
    blob[blob.size() / 2] ^= 0xFFu;
    CHECK(!cyphys::cook::deserializeShape(blob).ok());

    // 4. SceneQueries: Simple vs Complex vs Visibility + AlphaTest UV hook + ShapeCast + Overlap
    cyphys::SceneQueries scene;
    // Place a dual-shape body: Simple = large Box at Y=0..2, Complex/Visibility = flat quad at Y=0 with UV [0..1]
    auto simpleBox = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{2.0f, 2.0f, 2.0f});
    cyphys::cook::MeshInput visQuad;
    visQuad.vertices = {{-2.0f, 0.0f, -2.0f}, {2.0f, 0.0f, -2.0f}, {-2.0f, 0.0f, 2.0f}, {2.0f, 0.0f, 2.0f}};
    visQuad.uvs = {{0.0f, 0.0f}, {1.0f, 0.0f}, {0.0f, 1.0f}, {1.0f, 1.0f}};
    visQuad.indices = {0, 2, 1, 1, 2, 3};
    visQuad.triangleMaterialSlots = {7, 7};
    auto visMesh = cyphys::cook::cookTriangleMesh(visQuad).value;

    cyphys::QueryBodyEntry entry{};
    entry.bodyId = cyphys::BodyId{1, 1};
    entry.transform = cyphys::WorldTransform{{100000.0, 0.0, -250000.0}, cyphys::Quat::identity()};
    entry.layer = cyphys::BroadPhaseLayer::Static;
    entry.filter = {cyphys::CollisionChannel::WorldStatic, cyphys::kAllChannelsMask, 0};
    entry.simpleShape = simpleBox;
    entry.complexShape = visMesh;
    entry.visibilityShape = visMesh;
    scene.upsertBody(entry);

    const cyphys::WorldPos rayOrigin{100000.0, 10.0, -250000.0};
    const cyphys::Vec3 rayDown{0.0f, -1.0f, 0.0f};

    // Simple query hits top of box at Y=2 (distance = 8)
    cyphys::QueryFilter qSimple{};
    qSimple.complexity = cyphys::QueryComplexity::Simple;
    cyphys::RaycastHit hitSimple{};
    CHECK(scene.raycast(rayOrigin, rayDown, 20.0f, qSimple, hitSimple));
    CHECK(cyphys::math::abs(hitSimple.distance - 8.0f) < 1e-4f);

    // Complex query hits quad at Y=0 (distance = 10)
    cyphys::QueryFilter qComplex{};
    qComplex.complexity = cyphys::QueryComplexity::Complex;
    cyphys::RaycastHit hitComplex{};
    CHECK(scene.raycast(rayOrigin, rayDown, 20.0f, qComplex, hitComplex));
    CHECK(cyphys::math::abs(hitComplex.distance - 10.0f) < 1e-4f);
    CHECK(hitComplex.materialSlotId == 7);

    // Visibility query with AlphaTest rejecting center UV (0.5, 0.5) must miss; accepting passes!
    cyphys::QueryFilter qVis{};
    qVis.complexity = cyphys::QueryComplexity::Visibility;
    qVis.alphaTest = [](cyphys::BodyId, uint32_t, uint16_t matSlot, float u, float v) {
        return matSlot == 7 && (std::fabs(u - 0.5f) > 0.2f || std::fabs(v - 0.5f) > 0.2f);
    };
    cyphys::RaycastHit hitVis{};
    CHECK(!scene.raycast(rayOrigin, rayDown, 20.0f, qVis, hitVis)); // center is alpha-clipped!
    CHECK(scene.raycast(rayOrigin + cyphys::Vec3d{1.5, 0.0, 1.5}, rayDown, 20.0f, qVis, hitVis)); // corner passes!

    // ShapeCast (sphere radius 0.5 swept downward toward Simple box top at Y=2 => stops at center Y=2.5, frac=7.5/20)
    cyphys::SphereShape castSphere(0.5f);
    cyphys::ShapeCastHit castHit{};
    CHECK(scene.shapeCast(castSphere, {rayOrigin, cyphys::Quat::identity()}, rayDown, 20.0f, qSimple, castHit));
    CHECK(cyphys::math::abs(castHit.fraction * 20.0f - 7.5f) < 0.02f);

    // Overlap query
    std::vector<cyphys::OverlapHit> overlaps;
    scene.overlap(castSphere, {entry.transform.position + cyphys::Vec3d{0.0, 2.2, 0.0}, cyphys::Quat::identity()}, qSimple, overlaps);
    CHECK(overlaps.size() == 1 && overlaps[0].bodyId == entry.bodyId);

    // 5. HeightField raycast
    cyphys::HeightFieldShape hf(4, 4, 1.0f, 1.0f, std::vector<float>(16, 1.5f));
    cyphys::LocalRayHit hfHit{};
    CHECK(hf.raycastLocal({1.5f, 5.0f, 1.5f}, {0.0f, -1.0f, 0.0f}, 10.0f, hfHit));
    CHECK(cyphys::math::abs(hfHit.t - 3.5f) < 1e-4f);

    if (gFailures == 0) {
        std::cout << "[PASS] QueriesVisibilityRegression\n";
        return 0;
    }
    return 1;
}
