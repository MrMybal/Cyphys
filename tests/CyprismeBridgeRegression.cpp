#include "cyphys/Cyphys.h"
#include "cyphys/bridge/CyprismeBridge.h"

#include <cyprisme/cook/Cooker.h>
#include <cyprisme/cook/Writer.h>
#include <cyprisme/runtime/Reader.h>

#include <cmath>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] CyprismeBridgeRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

// Builds a real Cyprisme RawMesh with:
//  - Material 0 (DefaultOpaque): solid ground quad at Y=0, X=[-2,2], Z=[-2,2]
//  - Material 1 (AlphaTested | BlocksVisibility | BlocksCollision): canopy quad at Y=2, X=[-2,2], Z=[-2,2], UV [0..1]
//  - Material 2 (RenderOnly | BlocksVisibility): decorative hologram at Y=4 (must be excluded from Complex collision!)
cyprisme::RawMesh makeTestCyprismeRawMesh() {
    cyprisme::RawMesh raw{};
    raw.materials.resize(3);
    raw.materials[0].name = "OpaqueFloor";
    raw.materials[0].flags = cyprisme::SurfaceFlags::DefaultOpaque;

    raw.materials[1].name = "AlphaFoliage";
    raw.materials[1].flags = cyprisme::SurfaceFlags::AlphaTested
                           | cyprisme::SurfaceFlags::BlocksCollision
                           | cyprisme::SurfaceFlags::BlocksVisibility;

    raw.materials[2].name = "RenderOnlyDeco";
    raw.materials[2].flags = cyprisme::SurfaceFlags::RenderOnly
                           | cyprisme::SurfaceFlags::Opaque
                           | cyprisme::SurfaceFlags::BlocksVisibility;

    auto addQuad = [&](float y, cyprisme::u16 matId) {
        const uint32_t base = static_cast<uint32_t>(raw.positions.size());
        raw.positions.push_back({-2.0f, y, -2.0f});
        raw.positions.push_back({ 2.0f, y, -2.0f});
        raw.positions.push_back({-2.0f, y,  2.0f});
        raw.positions.push_back({ 2.0f, y,  2.0f});
        for (int k = 0; k < 4; ++k) raw.normals.push_back({0.0f, 1.0f, 0.0f});
        raw.uv0.push_back({0.0f, 0.0f});
        raw.uv0.push_back({1.0f, 0.0f});
        raw.uv0.push_back({0.0f, 1.0f});
        raw.uv0.push_back({1.0f, 1.0f});

        const uint32_t firstIndex = static_cast<uint32_t>(raw.indices.size());
        raw.indices.push_back(base + 0); raw.indices.push_back(base + 2); raw.indices.push_back(base + 1);
        raw.indices.push_back(base + 1); raw.indices.push_back(base + 2); raw.indices.push_back(base + 3);
        raw.submeshes.push_back(cyprisme::RawSubmesh{static_cast<cyprisme::u32>(matId), firstIndex, 6u});
    };

    addQuad(0.0f, 0);
    addQuad(2.0f, 1);
    addQuad(4.0f, 2);
    return raw;
}

} // namespace

int main() {
    // 1. Cook a real CyprismeAsset via Cyprisme::Cook
    cyprisme::CookSettings cookSettings{};
    cookSettings.buildCollisionProxy = true;
    cookSettings.buildVisibilityProxy = true;
    auto cookedMeshRes = cyprisme::cookMesh(makeTestCyprismeRawMesh(), cookSettings);
    CHECK(cookedMeshRes.isOk());
    if (!cookedMeshRes.isOk()) {
        std::cerr << "cyprisme::cookMesh failed: " << cookedMeshRes.status().message << "\n";
        return 1;
    }
    cyprisme::CyprismeAsset asset = std::move(cookedMeshRes.value().asset);

    // 2. Cook Simple, Complex, and Visibility shapes via Cyphys::CyprismeBridge
    cyphys::bridge::CyprismeAssetCookOptions bridgeOpts{};
    bridgeOpts.preferEmbeddedUserChunks = false;
    auto physRes = cyphys::bridge::cookAssetPhysics(asset, bridgeOpts);
    CHECK(physRes.ok());
    if (!physRes.ok()) {
        std::cerr << "cookAssetPhysics failed: " << physRes.status.message << "\n";
        return 1;
    }
    const auto& cookedPhys = physRes.value;
    CHECK(cookedPhys.simpleShape != nullptr);
    CHECK(cookedPhys.complexShape != nullptr);
    CHECK(cookedPhys.visibilityShape != nullptr);
    CHECK(!cookedPhys.loadedFromUserChunks);

    // 3. Embed `.cyphys` blobs into CyprismeAsset UserChunks, write `.cyprisme` to memory,
    //    and reload via Dedicated-Server Fast Path (loadProxiesOnly=true, loadUserChunks=true -> ZERO render page decode!)
    CHECK(cyphys::bridge::writeShapesToUserChunks(asset, cookedPhys).ok());
    auto fileBytesRes = cyprisme::writeCyprismeToMemory(asset);
    CHECK(fileBytesRes.isOk());

    cyprisme::ReadOptions serverReadOpts{};
    serverReadOpts.loadAllPages = false;
    serverReadOpts.loadProxiesOnly = true;
    serverReadOpts.loadUserChunks = true;
    auto reloadedRes = cyprisme::readCyprismeFromMemory(
        cyprisme::ByteSpan(fileBytesRes.value().data(), fileBytesRes.value().size()), serverReadOpts);
    CHECK(reloadedRes.isOk());
    CHECK(reloadedRes.value().pages.empty()); // Proves ZERO render page decode!

    auto fromChunksRes = cyphys::bridge::readShapesFromUserChunks(reloadedRes.value());
    CHECK(fromChunksRes.ok());
    CHECK(fromChunksRes.value.loadedFromUserChunks);
    CHECK(fromChunksRes.value.simpleShape != nullptr);
    CHECK(fromChunksRes.value.complexShape != nullptr);
    CHECK(fromChunksRes.value.visibilityShape != nullptr);

    // 4. Mount into PhysicsWorld & verify Simple vs Complex vs Visibility + AlphaTest UV0 hook!
    cyphys::PhysicsWorldConfig worldCfg;
    worldCfg.workerThreads = 1;
    cyphys::PhysicsWorld world(worldCfg);

    cyphys::BodyDesc propDesc{};
    propDesc.motionType = cyphys::MotionType::Static;
    propDesc.transform.position = cyphys::bridge::toCyphysWorldPos(cyprisme::WorldPos{50000.0, 0.0, -50000.0});
    propDesc.shape = fromChunksRes.value.simpleShape;
    propDesc.complexShape = fromChunksRes.value.complexShape;
    propDesc.visibilityShape = fromChunksRes.value.visibilityShape;
    auto propBody = world.createBody(propDesc);
    CHECK(propBody.valid());

    const cyphys::WorldPos rayOrigin{50000.0, 10.0, -50000.0};
    const cyphys::Vec3 rayDown{0.0f, -1.0f, 0.0f};

    // 4a. Complex query must ignore RenderOnly quad at Y=4 and hit AlphaFoliage (BlocksCollision) at Y=2 (dist=8)!
    cyphys::QueryFilter qComplex{};
    qComplex.complexity = cyphys::QueryComplexity::Complex;
    cyphys::RaycastHit complexHit{};
    CHECK(world.queries().raycast(rayOrigin, rayDown, 20.0f, qComplex, complexHit));
    CHECK(cyphys::math::abs(complexHit.distance - 8.0f) < 0.05f);

    // 4b. Visibility query with AlphaTest rejecting center UV (0.5, 0.5) on Material 1 (AlphaTested):
    //     Center ray skips RenderOnly(Y=4)? Wait: RenderOnly has BlocksVisibility=true -> hits Y=4 first!
    //     So test ray starting at Y=3.5 (between Y=4 and Y=2):
    //       - At center (u=0.5, v=0.5), AlphaTest rejects Material 1 (Y=2) -> passes straight through to OpaqueFloor at Y=0 (dist=3.5)!
    //       - At corner (x=+1.5, z=+1.5 -> u=0.875, v=0.875), AlphaTest accepts Material 1 -> stops at Y=2 (dist=1.5)!
    cyphys::QueryFilter qVis{};
    qVis.complexity = cyphys::QueryComplexity::Visibility;
    int alphaCallbackCalls = 0;
    qVis.alphaTest = [&](cyphys::BodyId, uint32_t, uint16_t matSlot, float u, float v) {
        ++alphaCallbackCalls;
        if (matSlot == 1) {
            return (std::fabs(u - 0.5f) > 0.25f || std::fabs(v - 0.5f) > 0.25f);
        }
        return true;
    };

    cyphys::RaycastHit visCenterHit{};
    CHECK(world.queries().raycast({50000.0, 3.5, -50000.0}, rayDown, 10.0f, qVis, visCenterHit));
    CHECK(cyphys::math::abs(visCenterHit.distance - 3.5f) < 0.05f); // Passed through alpha hole at Y=2, hit solid Y=0!
    CHECK(visCenterHit.materialSlotId == 0);
    CHECK(alphaCallbackCalls > 0);

    cyphys::RaycastHit visCornerHit{};
    CHECK(world.queries().raycast({50001.5, 3.5, -49998.5}, rayDown, 10.0f, qVis, visCornerHit));
    CHECK(cyphys::math::abs(visCornerHit.distance - 1.5f) < 0.05f); // Hit solid leaf corner at Y=2!
    CHECK(visCornerHit.materialSlotId == 1);

    // 5. Dynamic sphere collides cleanly against Complex mesh cooked from CyprismeAsset!
    cyphys::BodyDesc ballDesc{};
    ballDesc.motionType = cyphys::MotionType::Dynamic;
    ballDesc.shape = std::make_shared<cyphys::SphereShape>(0.4f);
    ballDesc.transform.position = {50000.0, 3.0, -50000.0};
    auto ball = world.createBody(ballDesc);
    for (int f = 0; f < 90; ++f) {
        world.step(1.0f / 60.0f);
    }
    const auto ballPos = world.getBodyTransform(ball).position;
    CHECK(ballPos.isFinite());
    CHECK(ballPos.y > 2.2 && ballPos.y < 2.6); // Stopped on top of Y=2 mesh!

    if (gFailures == 0) {
        std::cout << "[PASS] CyprismeBridgeRegression (extractCollisionSource + extractVisibilityGeometry + UserChunks + AlphaTest UV0)\n";
        return 0;
    }
    return 1;
}
