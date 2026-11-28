#include "cyphys/bridge/CyprismeBridge.h"
#include "cyphys/cook/BinaryCodec.h"

#include <algorithm>
#include <unordered_map>
#include <vector>

namespace cyphys::bridge {

namespace {

void upsertUserChunk(cyprisme::CyprismeAsset& asset, uint32_t fourCC, std::vector<uint8_t> payload) {
    for (auto& chunk : asset.userChunks) {
        if (chunk.fourCC == fourCC) {
            chunk.payload = std::move(payload);
            return;
        }
    }
    cyprisme::UserChunk chunk{};
    chunk.fourCC = fourCC;
    chunk.payload = std::move(payload);
    asset.userChunks.push_back(std::move(chunk));
}

} // namespace

Result<std::shared_ptr<Shape>> cookSimpleFromCyprisme(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeSimpleCookOptions& options) {
    auto extracted = cyprisme::extractCollisionSource(asset, options.extractOptions);
    if (!extracted.isOk()) {
        return Result<std::shared_ptr<Shape>>::Error(
            StatusCode::InvalidArgument,
            "Cyprisme extractCollisionSource failed: " + extracted.status().message);
    }

    const auto& geo = extracted.value();
    if (geo.positions.size() < 4 || geo.indices.size() < 3) {
        return Result<std::shared_ptr<Shape>>::Error(
            StatusCode::InvalidArgument, "Extracted collision geometry is empty");
    }

    std::vector<Vec3> verts;
    verts.reserve(geo.positions.size());
    for (const auto& p : geo.positions) {
        verts.push_back(Vec3{p.x, p.y, p.z});
    }

    if (options.useConvexDecomposition) {
        auto compRes = cook::decomposeConvex(verts, geo.indices, options.decompParams);
        if (!compRes.ok()) {
            return Result<std::shared_ptr<Shape>>::Error(compRes.status.code, compRes.status.message);
        }
        compRes.value->setFlags(ShapeFlag_SimpleCollision);
        return Result<std::shared_ptr<Shape>>::Ok(std::static_pointer_cast<Shape>(compRes.value));
    }

    auto hullRes = cook::cookConvexHull(verts, options.convexParams);
    if (!hullRes.ok()) {
        return Result<std::shared_ptr<Shape>>::Error(hullRes.status.code, hullRes.status.message);
    }
    hullRes.value->setFlags(ShapeFlag_SimpleCollision);
    return Result<std::shared_ptr<Shape>>::Ok(std::static_pointer_cast<Shape>(hullRes.value));
}

Result<std::shared_ptr<TriangleMeshShape>> cookComplexFromCyprisme(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeComplexCookOptions& options) {
    auto extracted = cyprisme::extractCollisionSource(asset, options.extractOptions);
    if (!extracted.isOk()) {
        return Result<std::shared_ptr<TriangleMeshShape>>::Error(
            StatusCode::InvalidArgument,
            "Cyprisme extractCollisionSource failed: " + extracted.status().message);
    }

    const auto& geo = extracted.value();
    const size_t triCount = geo.indices.size() / 3u;
    if (geo.positions.empty() || triCount == 0) {
        return Result<std::shared_ptr<TriangleMeshShape>>::Error(
            StatusCode::InvalidArgument, "Extracted complex collision geometry is empty");
    }

    cook::MeshInput input{};
    input.vertices.reserve(geo.positions.size());
    for (const auto& p : geo.positions) {
        input.vertices.push_back(Vec3{p.x, p.y, p.z});
    }

    input.indices.reserve(geo.indices.size());
    input.triangleMaterialSlots.reserve(triCount);
    input.triangleSurfaceFlags.reserve(triCount);

    for (size_t t = 0; t < triCount; ++t) {
        const cyprisme::SurfaceFlags sf = (t < geo.triangleFlags.size())
            ? geo.triangleFlags[t]
            : cyprisme::SurfaceFlags::DefaultOpaque;
        // Respect Cyprisme surface flags: skip RenderOnly or non-collision triangles.
        if (cyprisme::hasFlag(sf, cyprisme::SurfaceFlags::RenderOnly)
            || !cyprisme::hasFlag(sf, cyprisme::SurfaceFlags::BlocksCollision)) {
            continue;
        }
        input.indices.push_back(geo.indices[t * 3u + 0u]);
        input.indices.push_back(geo.indices[t * 3u + 1u]);
        input.indices.push_back(geo.indices[t * 3u + 2u]);
        input.triangleMaterialSlots.push_back(t < geo.triangleMaterialIds.size() ? geo.triangleMaterialIds[t] : 0u);
        input.triangleSurfaceFlags.push_back(toCyphysSurfaceFlags(sf));
    }

    if (input.indices.empty()) {
        return Result<std::shared_ptr<TriangleMeshShape>>::Error(
            StatusCode::InvalidArgument, "No BlocksCollision triangles found in CyprismeAsset");
    }

    cook::BvhCookParams bvhParams = options.bvhParams;
    bvhParams.shapeFlags = ShapeFlag_ComplexCollision;
    return cook::cookTriangleMesh(input, bvhParams);
}

Result<std::shared_ptr<TriangleMeshShape>> cookVisibilityFromCyprisme(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeVisibilityCookOptions& options) {
    auto extracted = cyprisme::extractVisibilityGeometry(asset, options.extractOptions);
    if (!extracted.isOk()) {
        return Result<std::shared_ptr<TriangleMeshShape>>::Error(
            StatusCode::InvalidArgument,
            "Cyprisme extractVisibilityGeometry failed: " + extracted.status().message);
    }

    const auto& geo = extracted.value();
    const size_t triCount = geo.indices.size() / 3u;
    if (geo.positions.empty() || triCount == 0) {
        return Result<std::shared_ptr<TriangleMeshShape>>::Error(
            StatusCode::InvalidArgument, "Extracted visibility geometry is empty");
    }

    // Index alpha-tested triangle UV records by original triangle index for O(1) lookup.
    std::unordered_map<uint32_t, const cyprisme::AlphaTestTriangleUv*> alphaUvMap;
    alphaUvMap.reserve(geo.alphaTestTriangles.size());
    for (const auto& at : geo.alphaTestTriangles) {
        alphaUvMap[at.triangleIndex] = &at;
    }

    cook::MeshInput input{};
    input.vertices.reserve(geo.positions.size() + geo.alphaTestTriangles.size() * 3u);
    const bool emitUvs = !geo.alphaTestTriangles.empty();
    if (emitUvs) {
        input.uvs.reserve(geo.positions.size() + geo.alphaTestTriangles.size() * 3u);
    }

    for (const auto& p : geo.positions) {
        input.vertices.push_back(Vec3{p.x, p.y, p.z});
        if (emitUvs) {
            input.uvs.push_back(Vec2{0.0f, 0.0f});
        }
    }

    input.indices.reserve(geo.indices.size());
    input.triangleMaterialSlots.reserve(triCount);
    input.triangleSurfaceFlags.reserve(triCount);

    for (size_t t = 0; t < triCount; ++t) {
        const cyprisme::SurfaceFlags sf = (t < geo.triangleFlags.size())
            ? geo.triangleFlags[t]
            : cyprisme::SurfaceFlags::DefaultOpaque;
        if (!cyprisme::hasFlag(sf, cyprisme::SurfaceFlags::BlocksVisibility)) {
            continue;
        }

        uint32_t i0 = geo.indices[t * 3u + 0u];
        uint32_t i1 = geo.indices[t * 3u + 1u];
        uint32_t i2 = geo.indices[t * 3u + 2u];
        uint16_t matSlot = (t < geo.triangleMaterialIds.size()) ? geo.triangleMaterialIds[t] : 0u;

        // For AlphaTested triangles with exact per-corner UV0s, emit dedicated UV-accurate vertices
        // so welded seams never distort UV interpolation during Visibility alpha-test raycasts.
        const auto uvIt = alphaUvMap.find(static_cast<uint32_t>(t));
        if (emitUvs && uvIt != alphaUvMap.end()) {
            const auto* at = uvIt->second;
            const uint32_t base = static_cast<uint32_t>(input.vertices.size());
            input.vertices.push_back(Vec3{geo.positions[i0].x, geo.positions[i0].y, geo.positions[i0].z});
            input.vertices.push_back(Vec3{geo.positions[i1].x, geo.positions[i1].y, geo.positions[i1].z});
            input.vertices.push_back(Vec3{geo.positions[i2].x, geo.positions[i2].y, geo.positions[i2].z});
            input.uvs.push_back(Vec2{at->uv0.x, at->uv0.y});
            input.uvs.push_back(Vec2{at->uv1.x, at->uv1.y});
            input.uvs.push_back(Vec2{at->uv2.x, at->uv2.y});
            i0 = base + 0u;
            i1 = base + 1u;
            i2 = base + 2u;
            matSlot = at->materialSlotId;
        }

        input.indices.push_back(i0);
        input.indices.push_back(i1);
        input.indices.push_back(i2);
        input.triangleMaterialSlots.push_back(matSlot);
        input.triangleSurfaceFlags.push_back(toCyphysSurfaceFlags(sf));
    }

    if (input.indices.empty()) {
        return Result<std::shared_ptr<TriangleMeshShape>>::Error(
            StatusCode::InvalidArgument, "No BlocksVisibility triangles found in CyprismeAsset");
    }

    cook::BvhCookParams bvhParams = options.bvhParams;
    bvhParams.shapeFlags = ShapeFlag_VisibilityCollision;
    return cook::cookTriangleMesh(input, bvhParams);
}

Status writeShapesToUserChunks(
    cyprisme::CyprismeAsset& asset,
    const CookedCyprismePhysics& cooked) {
    if (cooked.simpleShape) {
        std::vector<uint8_t> blob;
        Status st = cook::serializeShape(*cooked.simpleShape, blob);
        if (!st.ok()) return st;
        upsertUserChunk(asset, kCyphysSimpleChunkFourCC, std::move(blob));
    }
    if (cooked.complexShape) {
        std::vector<uint8_t> blob;
        Status st = cook::serializeShape(*cooked.complexShape, blob);
        if (!st.ok()) return st;
        upsertUserChunk(asset, kCyphysComplexChunkFourCC, std::move(blob));
    }
    if (cooked.visibilityShape) {
        std::vector<uint8_t> blob;
        Status st = cook::serializeShape(*cooked.visibilityShape, blob);
        if (!st.ok()) return st;
        upsertUserChunk(asset, kCyphysVisibilityChunkFourCC, std::move(blob));
    }
    return Status::Ok();
}

Result<CookedCyprismePhysics> readShapesFromUserChunks(const cyprisme::CyprismeAsset& asset) {
    CookedCyprismePhysics out{};
    bool foundAny = false;

    if (const auto* chunk = asset.findUserChunk(kCyphysSimpleChunkFourCC)) {
        auto res = cook::deserializeShape(chunk->payload);
        if (!res.ok()) {
            return Result<CookedCyprismePhysics>::Error(res.status.code, "Corrupt CPHS UserChunk: " + res.status.message);
        }
        out.simpleShape = std::move(res.value);
        foundAny = true;
    }
    if (const auto* chunk = asset.findUserChunk(kCyphysComplexChunkFourCC)) {
        auto res = cook::deserializeShape(chunk->payload);
        if (!res.ok() || res.value->type() != ShapeType::TriangleMesh) {
            return Result<CookedCyprismePhysics>::Error(StatusCode::CorruptData, "Corrupt CPHC UserChunk");
        }
        out.complexShape = std::static_pointer_cast<TriangleMeshShape>(std::move(res.value));
        foundAny = true;
    }
    if (const auto* chunk = asset.findUserChunk(kCyphysVisibilityChunkFourCC)) {
        auto res = cook::deserializeShape(chunk->payload);
        if (!res.ok() || res.value->type() != ShapeType::TriangleMesh) {
            return Result<CookedCyprismePhysics>::Error(StatusCode::CorruptData, "Corrupt CPHV UserChunk");
        }
        out.visibilityShape = std::static_pointer_cast<TriangleMeshShape>(std::move(res.value));
        foundAny = true;
    }

    if (!foundAny) {
        return Result<CookedCyprismePhysics>::Error(StatusCode::NotFound, "No Cyphys UserChunks found in CyprismeAsset");
    }
    out.loadedFromUserChunks = true;
    return Result<CookedCyprismePhysics>::Ok(std::move(out));
}

Result<CookedCyprismePhysics> cookAssetPhysics(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeAssetCookOptions& options) {
    CookedCyprismePhysics out{};

    if (options.preferEmbeddedUserChunks) {
        auto pre = readShapesFromUserChunks(asset);
        if (pre.ok()) {
            out = std::move(pre.value);
        }
    }

    if (options.cookSimple && !out.simpleShape) {
        auto res = cookSimpleFromCyprisme(asset, options.simple);
        if (!res.ok()) return Result<CookedCyprismePhysics>::Error(res.status.code, res.status.message);
        out.simpleShape = std::move(res.value);
        out.loadedFromUserChunks = false;
    }
    if (options.cookComplex && !out.complexShape) {
        auto res = cookComplexFromCyprisme(asset, options.complex);
        if (!res.ok()) return Result<CookedCyprismePhysics>::Error(res.status.code, res.status.message);
        out.complexShape = std::move(res.value);
        out.loadedFromUserChunks = false;
    }
    if (options.cookVisibility && !out.visibilityShape) {
        auto res = cookVisibilityFromCyprisme(asset, options.visibility);
        if (!res.ok()) return Result<CookedCyprismePhysics>::Error(res.status.code, res.status.message);
        out.visibilityShape = std::move(res.value);
        out.loadedFromUserChunks = false;
    }

    return Result<CookedCyprismePhysics>::Ok(std::move(out));
}

} // namespace cyphys::bridge
