#include "cyphys/bridge/CyprismeBridge.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/cook/BinaryCodec.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <type_traits>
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

namespace {

/// Column-major double 4x4 (same layout as cyprisme::Mat4) used to compose bind matrices exactly.
struct BoneMat4d {
    double m[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
};

BoneMat4d toMat4d(const cyprisme::Mat4& src) noexcept {
    BoneMat4d out{};
    for (int i = 0; i < 16; ++i) out.m[i] = static_cast<double>(src.m[i]);
    return out;
}

BoneMat4d mulMat4d(const BoneMat4d& a, const BoneMat4d& b) noexcept {
    BoneMat4d r{};
    for (int c = 0; c < 4; ++c) {
        for (int row = 0; row < 4; ++row) {
            double s = 0.0;
            for (int k = 0; k < 4; ++k) {
                s += a.m[k * 4 + row] * b.m[c * 4 + k];
            }
            r.m[c * 4 + row] = s;
        }
    }
    return r;
}

/// Splits an affine bone matrix into (position, rotation) + uniform scale. Non-uniform scale (beyond
/// `tolerance`, relative), mirroring and degenerate / non-finite matrices are rejected.
Status decomposeBoneMatrix(
    const BoneMat4d& w, float tolerance, const std::string& boneName,
    WorldTransform& outTf, double& outScale) {
    const Vec3d c0{w.m[0], w.m[1], w.m[2]};
    const Vec3d c1{w.m[4], w.m[5], w.m[6]};
    const Vec3d c2{w.m[8], w.m[9], w.m[10]};
    const Vec3d t{w.m[12], w.m[13], w.m[14]};
    const double s0 = c0.length();
    const double s1 = c1.length();
    const double s2 = c2.length();
    if (!c0.isFinite() || !c1.isFinite() || !c2.isFinite() || !t.isFinite()
        || !(s0 > 1e-12) || !(s1 > 1e-12) || !(s2 > 1e-12)) {
        return Status::Error(StatusCode::InvalidArgument, "Degenerate bind matrix on bone '" + boneName + "'");
    }
    const double sMax = (std::max)({s0, s1, s2});
    const double sMin = (std::min)({s0, s1, s2});
    if ((sMax - sMin) > static_cast<double>((cyskalyr::max)(tolerance, 0.0f)) * sMax) {
        return Status::Error(StatusCode::InvalidArgument,
            "Non-uniform bind scale on bone '" + boneName + "' is not supported by physics shapes");
    }
    if (c0.dot(c1.cross(c2)) < 0.0) {
        return Status::Error(StatusCode::InvalidArgument, "Mirrored (negative scale) bind matrix on bone '" + boneName + "'");
    }
    const Vec3d r0 = c0 * (1.0 / s0);
    const Vec3d r2 = r0.cross(c1).normalized(Vec3d{0.0, 0.0, 1.0});
    const Vec3d r1 = r2.cross(r0).normalized(Vec3d{0.0, 1.0, 0.0});
    const Mat3 rotMat{r0.toFloat(), r1.toFloat(), r2.toFloat()};
    outTf = WorldTransform{WorldPos{t.x, t.y, t.z}, Quat::fromMat3(rotMat).normalized()};
    outScale = (s0 + s1 + s2) / 3.0;
    return Status::Ok();
}

Vec3 transformPointByMat4(const cyprisme::Mat4& m, const Vec3& p) noexcept {
    return Vec3{
        m.m[0] * p.x + m.m[4] * p.y + m.m[8] * p.z + m.m[12],
        m.m[1] * p.x + m.m[5] * p.y + m.m[9] * p.z + m.m[13],
        m.m[2] * p.x + m.m[6] * p.y + m.m[10] * p.z + m.m[14],
    };
}

// Builds a quaternion rotating local +Y axis onto unit vector `targetAxis`.
Quat rotationFromYToAxis(const Vec3& targetAxis) noexcept {
    const Vec3 u = Vec3::unitY();
    const Vec3 v = targetAxis.normalized(u);
    const float d = u.dot(v);
    if (d > 0.9999f) return Quat::identity();
    if (d < -0.9999f) return Quat::fromAxisAngle(Vec3::unitX(), cyskalyr::kPi);
    const Vec3 axis = u.cross(v).normalized(Vec3::unitX());
    return Quat::fromAxisAngle(axis, math::safeAcos(d));
}

} // namespace

Result<SkeletalPhysicsAsset> cookSkeletalPhysicsFromCyprisme(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeSkeletalCookOptions& options) {
    const auto& bones = asset.skeletal.bones;
    if (bones.empty()) {
        return Result<SkeletalPhysicsAsset>::Error(
            StatusCode::InvalidArgument, "CyprismeAsset contains no skeletal bones");
    }

    const size_t boneCount = bones.size();

    // 1. Bind-pose world matrices: exact (double) composition of the full local matrices, so a scale
    //    anywhere in the hierarchy (e.g. a rig authored in centimetres) moves child pivots correctly.
    //    Each world matrix is then split into an unscaled WorldTransform + uniform scale.
    std::vector<BoneMat4d> bindWorldMats(boneCount);
    std::vector<WorldTransform> bindWorlds(boneCount, WorldTransform::identity());
    std::vector<uint8_t> computed(boneCount, 0);
    for (size_t pass = 0; pass < boneCount; ++pass) {
        bool anyLeft = false;
        bool progressed = false;
        for (size_t i = 0; i < boneCount; ++i) {
            if (computed[i]) continue;
            const int32_t p = bones[i].parentIndex;
            const BoneMat4d local = toMat4d(bones[i].bindLocalMatrix);
            if (p < 0 || static_cast<size_t>(p) >= boneCount) {
                bindWorldMats[i] = local;
            } else if (computed[static_cast<size_t>(p)]) {
                bindWorldMats[i] = mulMat4d(bindWorldMats[static_cast<size_t>(p)], local);
            } else {
                anyLeft = true;
                continue;
            }
            double scale = 1.0;
            Status st = decomposeBoneMatrix(bindWorldMats[i], options.nonUniformScaleTolerance, bones[i].name, bindWorlds[i], scale);
            if (!st.ok()) return Result<SkeletalPhysicsAsset>::Error(st.code, st.message);
            computed[i] = 1;
            progressed = true;
        }
        if (!anyLeft) break;
        if (!progressed) break;
    }
    for (size_t i = 0; i < boneCount; ++i) {
        if (!computed[i]) {
            return Result<SkeletalPhysicsAsset>::Error(
                StatusCode::InvalidArgument,
                "Skeleton parent hierarchy contains a cycle (bone '" + bones[i].name + "')");
        }
    }

    // Scale of each inverse bind matrix: mesh -> bone-local points are multiplied by it so that the
    // per-bone clouds live in the UNSCALED bone frame used by the physics bodies (world units).
    std::vector<float> invBindScale(boneCount, 1.0f);
    for (size_t i = 0; i < boneCount; ++i) {
        WorldTransform ignored{};
        double s = 1.0;
        Status st = decomposeBoneMatrix(toMat4d(bones[i].inverseBindMatrix), options.nonUniformScaleTolerance, bones[i].name, ignored, s);
        if (!st.ok()) return Result<SkeletalPhysicsAsset>::Error(st.code, "Inverse bind matrix: " + st.message);
        invBindScale[i] = static_cast<float>(1.0 / s);
    }

    // 2. Collect bone-local vertex clouds from resident skinned pages using GpuSkinWeights.
    std::vector<std::vector<Vec3>> boneLocalVerts(boneCount);
    for (const auto& page : asset.pages) {
        if (!page.hasSkinning || page.skinWeights.size() < page.vertexCount) continue;
        for (uint32_t v = 0; v < page.vertexCount; ++v) {
            const cyprisme::Vec3 mp = asset.decodePosition(page, v);
            const Vec3 meshPos{mp.x, mp.y, mp.z};
            const auto& sw = page.skinWeights[v];
            const uint16_t bIdx[4] = {
                static_cast<uint16_t>(sw.boneIndices01 & 0xFFFFu),
                static_cast<uint16_t>((sw.boneIndices01 >> 16) & 0xFFFFu),
                static_cast<uint16_t>(sw.boneIndices23 & 0xFFFFu),
                static_cast<uint16_t>((sw.boneIndices23 >> 16) & 0xFFFFu),
            };
            const float bW[4] = {
                static_cast<float>(sw.weights01 & 0xFFFFu) / 65535.0f,
                static_cast<float>((sw.weights01 >> 16) & 0xFFFFu) / 65535.0f,
                static_cast<float>(sw.weights23 & 0xFFFFu) / 65535.0f,
                static_cast<float>((sw.weights23 >> 16) & 0xFFFFu) / 65535.0f,
            };
            for (int k = 0; k < 4; ++k) {
                if (bW[k] >= options.minBoneWeight && bIdx[k] < boneCount) {
                    const Vec3 localPt = transformPointByMat4(bones[bIdx[k]].inverseBindMatrix, meshPos) * invBindScale[bIdx[k]];
                    boneLocalVerts[bIdx[k]].push_back(localPt);
                }
            }
        }
    }

    // 3. Build per-bone collision shapes (FittedCapsule or PerBoneConvexHull) and joint anchors.
    SkeletalPhysicsAsset outAsset{};
    outAsset.bones.resize(boneCount);

    std::vector<float> boneVolumes(boneCount, 0.01f);
    float totalVol = 0.0f;

    for (size_t i = 0; i < boneCount; ++i) {
        auto& dst = outAsset.bones[i];
        dst.name = bones[i].name;
        dst.parentIndex = bones[i].parentIndex;
        dst.bindWorldTransform = bindWorlds[i];
        dst.jointType = JointType::ConeTwist;
        dst.swingLimitY = options.defaultSwingLimitRad;
        dst.swingLimitZ = options.defaultSwingLimitRad;
        dst.twistLower = -options.defaultTwistLimitRad;
        dst.twistUpper = options.defaultTwistLimitRad;
        dst.hitboxTag = static_cast<uint32_t>(i);

        const auto& pts = boneLocalVerts[i];
        if (options.shapeMode == SkeletalBoneShapeMode::PerBoneConvexHull && pts.size() >= 4) {
            auto hullRes = cook::cookConvexHull(pts, options.convexParams);
            if (hullRes.ok()) {
                dst.shape = hullRes.value;
                dst.shapeLocalOffset = Transform::identity();
                boneVolumes[i] = (cyskalyr::max)(hullRes.value->volume(), 1e-9f);
                totalVol += boneVolumes[i];
                continue;
            }
        }

        // FittedCapsule (default, or fallback if a bone has < 4 skinned vertices)
        if (!pts.empty()) {
            Aabb3f box = Aabb3f::empty();
            for (const Vec3& p : pts) box.expand(p);
            const Vec3 center = box.center();
            const Vec3 ext = box.extents();

            int majorAxis = 1;
            if (ext.x >= ext.y && ext.x >= ext.z) majorAxis = 0;
            else if (ext.z >= ext.x && ext.z >= ext.y) majorAxis = 2;

            const Vec3 axisVec = (majorAxis == 0) ? Vec3::unitX() : ((majorAxis == 1) ? Vec3::unitY() : Vec3::unitZ());
            const float minorA = ext[(majorAxis + 1) % 3];
            const float minorB = ext[(majorAxis + 2) % 3];
            const float radius = (cyskalyr::max)(0.5f * (minorA + minorB), 0.04f);
            const float halfHeight = (cyskalyr::max)(ext[majorAxis] - radius, 0.02f);

            dst.shape = std::make_shared<CapsuleShape>(radius, halfHeight);
            dst.shapeLocalOffset = Transform{center, rotationFromYToAxis(axisVec)};
            boneVolumes[i] = dst.shape->computeMassProperties(1.0f).volume;
        } else {
            // Fallback capsule oriented toward first child if bone has no skinned vertices
            Vec3 seg{0.0f, options.fallbackBoneHalfHeight * 2.0f, 0.0f};
            for (size_t c = 0; c < boneCount; ++c) {
                if (bones[c].parentIndex == static_cast<int32_t>(i)) {
                    seg = bindWorlds[i].inverseTransformPointFloat(bindWorlds[c].position);
                    break;
                }
            }
            const float len = seg.length();
            const float rad = options.fallbackBoneRadius;
            const float hh = (cyskalyr::max)(0.5f * len - rad, 0.02f);
            dst.shape = std::make_shared<CapsuleShape>(rad, hh);
            dst.shapeLocalOffset = Transform{seg * 0.5f, rotationFromYToAxis(seg.normalized(Vec3::unitY()))};
            boneVolumes[i] = dst.shape->computeMassProperties(1.0f).volume;
        }
        totalVol += boneVolumes[i];
    }

    // Distribute totalCharacterMass proportionally by volume and compute exact parent/child joint anchors.
    // Anchor convention (see SkeletalBoneSetup / header): the joint frames coincide at bind pose:
    //   parentAnchor = child pivot expressed in the parent's unscaled bone frame, rotation = R_bind
    //                  (= parentBind.rot^-1 * childBind.rot), childAnchor = identity.
    // A drive targeting animation rotation qRel = qParent^-1 * qChild must therefore use
    //   target = parentAnchor.rot^-1 * qRel * childAnchor.rot   (identity when the pose is the bind pose).
    for (size_t i = 0; i < boneCount; ++i) {
        auto& dst = outAsset.bones[i];
        dst.mass = (cyskalyr::max)(options.totalCharacterMass * (boneVolumes[i] / (cyskalyr::max)(totalVol, 1e-4f)), 0.5f);
        if (dst.parentIndex >= 0 && static_cast<size_t>(dst.parentIndex) < boneCount) {
            const auto& pWorld = bindWorlds[static_cast<size_t>(dst.parentIndex)];
            const auto& cWorld = bindWorlds[i];
            dst.parentAnchor = Transform{
                pWorld.inverseTransformPointFloat(cWorld.position),
                (pWorld.rotation.conjugate() * cWorld.rotation).normalized(),
            };
            dst.childAnchor = Transform::identity();
        }
    }

    return Result<SkeletalPhysicsAsset>::Ok(std::move(outAsset));
}

Result<std::shared_ptr<TriangleMeshShape>> cookDeformableMeshFromCyprismePage(
    const cyprisme::CyprismeAsset& asset,
    const cyprisme::MeshletPageData& page,
    const cook::BvhCookParams& params) {
    using R = Result<std::shared_ptr<TriangleMeshShape>>;
    if (page.vertexCount == 0 || page.meshlets.empty()) {
        return R::Error(StatusCode::InvalidArgument, "Cyprisme page has no vertices or meshlets");
    }
    cook::MeshInput input{};
    input.vertices.resize(page.vertexCount);
    for (uint32_t v = 0; v < page.vertexCount; ++v) {
        const cyprisme::Vec3 p = asset.decodePosition(page, v);
        input.vertices[v] = Vec3{p.x, p.y, p.z};
    }
    for (const auto& m : page.meshlets) {
        const uint64_t triEnd = static_cast<uint64_t>(m.triangleOffset) + static_cast<uint64_t>(m.triangleCount) * 3u;
        if (triEnd > page.meshletTriangles.size()) {
            return R::Error(StatusCode::CorruptData, "Cyprisme meshlet triangle range out of bounds");
        }
        for (uint32_t t = 0; t < m.triangleCount; ++t) {
            for (uint32_t k = 0; k < 3; ++k) {
                const uint32_t local = page.meshletTriangles[m.triangleOffset + t * 3u + k];
                const uint64_t slot = static_cast<uint64_t>(m.vertexOffset) + local;
                if (local >= m.vertexCount || slot >= page.meshletVertices.size()) {
                    return R::Error(StatusCode::CorruptData, "Cyprisme meshlet vertex reference out of bounds");
                }
                const uint32_t pageVertex = page.meshletVertices[static_cast<size_t>(slot)];
                if (pageVertex >= page.vertexCount) {
                    return R::Error(StatusCode::CorruptData, "Cyprisme meshlet vertex index exceeds page vertex count");
                }
                input.indices.push_back(pageVertex);
            }
        }
    }
    if (input.indices.empty()) {
        return R::Error(StatusCode::InvalidArgument, "Cyprisme page has no triangles");
    }
    // cookTriangleMesh keeps the vertex array as given (only triangles are reordered), so vertex i of
    // the cooked mesh is page vertex i: exactly what refitDeformableMeshFromCyprismePage expects.
    return cook::cookTriangleMesh(input, params);
}

Status tryRefitDeformableMeshFromCyprismePage(
    const cyprisme::CyprismeAsset& asset,
    const cyprisme::MeshletPageData& page,
    std::span<const cyprisme::Mat4> boneSkinMatrices,
    TriangleMeshShape& targetMesh,
    std::vector<Vec3>& scratchCyphys) {
    // Skinning writes straight into the Cyphys vertex buffer (no intermediate Vec3 -> Vec3 copy).
    static_assert(sizeof(Vec3) == sizeof(cyprisme::Vec3) && alignof(Vec3) == alignof(cyprisme::Vec3),
        "cyphys::Vec3 and cyprisme::Vec3 must share layout");
    static_assert(std::is_standard_layout_v<Vec3> && std::is_standard_layout_v<cyprisme::Vec3>
        && std::is_trivially_copyable_v<Vec3> && std::is_trivially_copyable_v<cyprisme::Vec3>,
        "cyphys::Vec3 and cyprisme::Vec3 must be plain float3 structs");
    static_assert(offsetof(Vec3, x) == offsetof(cyprisme::Vec3, x) && offsetof(Vec3, y) == offsetof(cyprisme::Vec3, y)
        && offsetof(Vec3, z) == offsetof(cyprisme::Vec3, z), "cyphys::Vec3 and cyprisme::Vec3 member offsets differ");

    if (page.vertexCount == 0) {
        return Status::Error(StatusCode::InvalidArgument, "Cyprisme page has no vertices");
    }
    if (!page.hasSkinning || page.skinWeights.size() < page.vertexCount) {
        return Status::Error(StatusCode::InvalidArgument, "Cyprisme page has no skin weights");
    }
    if (targetMesh.vertices().size() != page.vertexCount) {
        return Status::Error(StatusCode::InvalidArgument,
            "Target mesh vertex count does not match the page: cook it with cookDeformableMeshFromCyprismePage");
    }
    if (scratchCyphys.size() < page.vertexCount) {
        scratchCyphys.resize(page.vertexCount);
    }

    cyprisme::evaluatePageSkinning(
        asset,
        page,
        boneSkinMatrices,
        std::span<cyprisme::Vec3>(reinterpret_cast<cyprisme::Vec3*>(scratchCyphys.data()), page.vertexCount));

    if (!targetMesh.refitVertices(scratchCyphys.data(), page.vertexCount)) {
        return Status::Error(StatusCode::InternalError, "TriangleMeshShape refit failed");
    }
    return Status::Ok();
}

bool refitDeformableMeshFromCyprismePage(
    const cyprisme::CyprismeAsset& asset,
    const cyprisme::MeshletPageData& page,
    std::span<const cyprisme::Mat4> boneSkinMatrices,
    TriangleMeshShape& targetMesh,
    std::vector<cyprisme::Vec3>& scratchDeformed,
    std::vector<Vec3>& scratchCyphys) {
    (void)scratchDeformed; // kept for API compatibility: skinning now writes directly into scratchCyphys
    return tryRefitDeformableMeshFromCyprismePage(asset, page, boneSkinMatrices, targetMesh, scratchCyphys).ok();
}

} // namespace cyphys::bridge
