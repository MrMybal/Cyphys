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

    // 6. Skeletal CyprismeAsset -> auto-generated SkeletalPhysicsAsset (Capsules & PerBoneConvexHulls) + Deformable BVH Refit!
    {
        cyprisme::RawMesh skelRaw{};
        skelRaw.materials.push_back(cyprisme::MaterialSlot{"Skin", cyprisme::SurfaceFlags::DefaultOpaque, 0.5f, 0});

        auto makeTranslation = [](float tx, float ty, float tz) {
            cyprisme::Mat4 m = cyprisme::Mat4::identity();
            m.m[12] = tx; m.m[13] = ty; m.m[14] = tz;
            return m;
        };

        // 2-bone skeleton: Root at (0, 1, 0), Head at (0, 2, 0)
        cyprisme::SkeletonBone rootBone{};
        rootBone.name = "Root";
        rootBone.parentIndex = -1;
        rootBone.bindLocalMatrix = makeTranslation(0.0f, 1.0f, 0.0f);
        rootBone.inverseBindMatrix = makeTranslation(0.0f, -1.0f, 0.0f);

        cyprisme::SkeletonBone headBone{};
        headBone.name = "Head";
        headBone.parentIndex = 0;
        headBone.bindLocalMatrix = makeTranslation(0.0f, 1.0f, 0.0f); // relative to Root -> world (0, 2, 0)
        headBone.inverseBindMatrix = makeTranslation(0.0f, -2.0f, 0.0f);

        skelRaw.skeleton = {rootBone, headBone};

        auto addSkinnedBox = [&](float cy, float he, cyprisme::u16 boneIdx) {
            const uint32_t base = static_cast<uint32_t>(skelRaw.positions.size());
            const float sx[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
            const float sy[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
            const float sz[8] = {-1, -1, -1, -1, 1, 1, 1, 1};
            for (int i = 0; i < 8; ++i) {
                skelRaw.positions.push_back({sx[i] * he, cy + sy[i] * he, sz[i] * he});
                skelRaw.normals.push_back({0, 1, 0});
                skelRaw.uv0.push_back({0, 0});
                skelRaw.skinBoneIndices.push_back({boneIdx, 0, 0, 0});
                skelRaw.skinBoneWeights.push_back({1.0f, 0.0f, 0.0f, 0.0f});
            }
            const uint32_t tris[36] = {
                0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7,
                0, 1, 5, 0, 5, 4, 2, 3, 7, 2, 7, 6,
                0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5,
            };
            const uint32_t firstIdx = static_cast<uint32_t>(skelRaw.indices.size());
            for (uint32_t t : tris) skelRaw.indices.push_back(base + t);
            skelRaw.submeshes.push_back(cyprisme::RawSubmesh{0, firstIdx, 36});
        };
        addSkinnedBox(1.0f, 0.35f, 0);
        addSkinnedBox(2.0f, 0.25f, 1);

        cyprisme::CookSettings skelCookSettings{};
        skelCookSettings.dynamicPositions = true;
        auto skelCooked = cyprisme::cookMesh(skelRaw, skelCookSettings);
        CHECK(skelCooked.isOk());

        const auto& skelCyAsset = skelCooked.value().asset;
        CHECK(skelCyAsset.skeletal.bones.size() == 2);

        // 6a. Auto-generate FittedCapsule SkeletalPhysicsAsset
        cyphys::bridge::CyprismeSkeletalCookOptions capOpts{};
        capOpts.shapeMode = cyphys::bridge::SkeletalBoneShapeMode::FittedCapsule;
        auto capSkelRes = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(skelCyAsset, capOpts);
        CHECK(capSkelRes.ok());
        CHECK(capSkelRes.value.bones.size() == 2);
        CHECK(capSkelRes.value.bones[0].shape->type() == cyphys::ShapeType::Capsule);

        // 6b. Auto-generate PerBoneConvexHull SkeletalPhysicsAsset
        cyphys::bridge::CyprismeSkeletalCookOptions hullOpts{};
        hullOpts.shapeMode = cyphys::bridge::SkeletalBoneShapeMode::PerBoneConvexHull;
        auto hullSkelRes = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(skelCyAsset, hullOpts);
        CHECK(hullSkelRes.ok());
        CHECK(hullSkelRes.value.bones.size() == 2);
        CHECK(hullSkelRes.value.bones[1].shape->type() == cyphys::ShapeType::ConvexHull);

        // Instantiate into PhysicsWorld + JointManager and step as dynamic ragdoll!
        cyphys::PhysicsWorld skelWorld(worldCfg);
        cyphys::JointManager skelJoints(skelWorld);
        cyphys::SkeletalPhysicsInstance skelInst(skelWorld, skelJoints);
        CHECK(skelInst.instantiate(hullSkelRes.value, cyphys::WorldTransform::identity(), cyphys::SkeletalBodyMode::Dynamic));
        for (int f = 0; f < 30; ++f) skelWorld.step(1.0f / 60.0f);
        CHECK(skelInst.isFinite());

        // 6c. Real-time Deformable TriangleMesh BVH8 Refit from Cyprisme CPU skinning!
        CHECK(!skelCyAsset.pages.empty());
        const auto& page = skelCyAsset.pages[0];
        cyphys::cook::MeshInput pageMeshIn;
        pageMeshIn.vertices.resize(page.vertexCount);
        for (uint32_t v = 0; v < page.vertexCount; ++v) {
            const auto p = skelCyAsset.decodePosition(page, v);
            pageMeshIn.vertices[v] = {p.x, p.y, p.z};
        }
        for (const auto& m : page.meshlets) {
            for (uint32_t t = 0; t < m.triangleCount; ++t) {
                const uint8_t l0 = page.meshletTriangles[m.triangleOffset + t * 3 + 0];
                const uint8_t l1 = page.meshletTriangles[m.triangleOffset + t * 3 + 1];
                const uint8_t l2 = page.meshletTriangles[m.triangleOffset + t * 3 + 2];
                pageMeshIn.indices.push_back(page.meshletVertices[m.vertexOffset + l0]);
                pageMeshIn.indices.push_back(page.meshletVertices[m.vertexOffset + l1]);
                pageMeshIn.indices.push_back(page.meshletVertices[m.vertexOffset + l2]);
            }
        }
        auto deformableMesh = cyphys::cook::cookTriangleMesh(pageMeshIn).value;

        // Skinning matrices lifting both bones +4.0m in Y
        const std::vector<cyprisme::Mat4> liftSkin = {
            makeTranslation(0.0f, 4.0f, 0.0f),
            makeTranslation(0.0f, 4.0f, 0.0f),
        };
        std::vector<cyprisme::Vec3> scratchDef;
        std::vector<cyphys::Vec3> scratchCy;
        CHECK(cyphys::bridge::refitDeformableMeshFromCyprismePage(
            skelCyAsset, page, liftSkin, *deformableMesh, scratchDef, scratchCy));

        // Raycast at Y = 6.0 (lifted Head box center) must hit the refitted BVH8!
        cyphys::LocalRayHit liftedHit{};
        CHECK(deformableMesh->raycastLocal({0.0f, 6.0f, -3.0f}, {0.0f, 0.0f, 1.0f}, 6.0f, liftedHit));
        CHECK(liftedHit.t > 2.5f && liftedHit.t < 3.0f);
    }

    // 7. Audit fixes: non-identity bind rotations (drive convention), scaled rigs, invalid hierarchies,
    //    deformable page cooker compatible with the refit.
    {
        // Column-major TRS (uniform scale) and its exact inverse.
        auto makeTRS = [](const cyphys::Quat& q, float s, const cyphys::Vec3& t) {
            const cyphys::Mat3 r = q.toMat3();
            cyprisme::Mat4 m = cyprisme::Mat4::identity();
            const cyphys::Vec3 cols[3] = {r.c0 * s, r.c1 * s, r.c2 * s};
            for (int c = 0; c < 3; ++c) {
                m.m[c * 4 + 0] = cols[c].x;
                m.m[c * 4 + 1] = cols[c].y;
                m.m[c * 4 + 2] = cols[c].z;
            }
            m.m[12] = t.x; m.m[13] = t.y; m.m[14] = t.z;
            return m;
        };
        struct Trs { cyphys::Quat q; float s; cyphys::Vec3 t; };
        auto compose = [](const Trs& a, const Trs& b) {
            return Trs{(a.q * b.q).normalized(), a.s * b.s, a.t + a.q.rotate(b.t * a.s)};
        };
        auto inverse = [](const Trs& a) {
            const cyphys::Quat qi = a.q.conjugate();
            return Trs{qi, 1.0f / a.s, qi.rotate(a.t) * (-1.0f / a.s)};
        };
        auto applyTrs = [](const Trs& a, const cyphys::Vec3& p) { return a.t + a.q.rotate(p * a.s); };
        auto quatAngle = [](const cyphys::Quat& a, const cyphys::Quat& b) {
            const float d = std::fabs(a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w);
            return 2.0f * cyphys::math::safeAcos(cyphys::math::min(d, 1.0f));
        };

        // Builds a 2-bone skinned RawMesh: one box per bone, authored in the bone's local frame
        // (local units) and transformed to model space through the bone's bind world TRS.
        auto buildRig = [&](const Trs& rootLocal, const Trs& childLocal,
                            const cyphys::Vec3& boxCenterLocal, const cyphys::Vec3& boxHalfLocal) {
            const Trs rootWorld = rootLocal;
            const Trs childWorld = compose(rootLocal, childLocal);
            cyprisme::RawMesh raw{};
            raw.materials.push_back(cyprisme::MaterialSlot{"Skin", cyprisme::SurfaceFlags::DefaultOpaque, 0.5f, 0});
            cyprisme::SkeletonBone b0{};
            b0.name = "Root";
            b0.parentIndex = -1;
            b0.bindLocalMatrix = makeTRS(rootLocal.q, rootLocal.s, rootLocal.t);
            const Trs inv0 = inverse(rootWorld);
            b0.inverseBindMatrix = makeTRS(inv0.q, inv0.s, inv0.t);
            cyprisme::SkeletonBone b1{};
            b1.name = "Child";
            b1.parentIndex = 0;
            b1.bindLocalMatrix = makeTRS(childLocal.q, childLocal.s, childLocal.t);
            const Trs inv1 = inverse(childWorld);
            b1.inverseBindMatrix = makeTRS(inv1.q, inv1.s, inv1.t);
            raw.skeleton = {b0, b1};
            const Trs worlds[2] = {rootWorld, childWorld};
            for (cyprisme::u16 bone = 0; bone < 2; ++bone) {
                const uint32_t base = static_cast<uint32_t>(raw.positions.size());
                const float sx[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
                const float sy[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
                const float sz[8] = {-1, -1, -1, -1, 1, 1, 1, 1};
                for (int i = 0; i < 8; ++i) {
                    const cyphys::Vec3 lp = boxCenterLocal + cyphys::Vec3{sx[i] * boxHalfLocal.x, sy[i] * boxHalfLocal.y, sz[i] * boxHalfLocal.z};
                    const cyphys::Vec3 mp = applyTrs(worlds[bone], lp);
                    raw.positions.push_back({mp.x, mp.y, mp.z});
                    raw.normals.push_back({0, 1, 0});
                    raw.uv0.push_back({0, 0});
                    raw.skinBoneIndices.push_back({bone, 0, 0, 0});
                    raw.skinBoneWeights.push_back({1.0f, 0.0f, 0.0f, 0.0f});
                }
                const uint32_t tris[36] = {0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                                           2, 3, 7, 2, 7, 6, 0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5};
                const uint32_t firstIdx = static_cast<uint32_t>(raw.indices.size());
                for (uint32_t t : tris) raw.indices.push_back(base + t);
                raw.submeshes.push_back(cyprisme::RawSubmesh{0, firstIdx, 36});
            }
            cyprisme::CookSettings cs{};
            cs.dynamicPositions = true;
            cs.positionQuantization = cyprisme::PositionQuantizationMode::Float32;
            auto cooked = cyprisme::cookMesh(raw, cs);
            CHECK(cooked.isOk());
            return std::move(cooked.value().asset);
        };

        // 7a. Non-identity bind rotations: a rig driven with its own bind pose must stay put.
        {
            const Trs rootLocal{cyphys::Quat::fromAxisAngle(cyphys::Vec3::unitZ(), 0.5f), 1.0f, {0.0f, 1.0f, 0.0f}};
            const Trs childLocal{cyphys::Quat::fromAxisAngle(cyphys::Vec3::unitX(), 1.0f), 1.0f, {0.0f, 0.8f, 0.0f}};
            const auto rig = buildRig(rootLocal, childLocal, {0.0f, 0.35f, 0.0f}, {0.08f, 0.3f, 0.08f});
            auto skel = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(rig);
            CHECK(skel.ok());
            if (skel.ok()) {
                const auto& bones = skel.value.bones;
                CHECK(bones.size() == 2);
                // Anchor convention: parentAnchor.rotation = R_bind, childAnchor = identity.
                CHECK(quatAngle(bones[1].parentAnchor.rotation, childLocal.q) < 1e-3f);
                CHECK((bones[1].parentAnchor.position - childLocal.t).length() < 1e-4f);
                CHECK(quatAngle(bones[1].childAnchor.rotation, cyphys::Quat::identity()) < 1e-6f);
                CHECK(quatAngle(bones[1].bindWorldTransform.rotation, (rootLocal.q * childLocal.q).normalized()) < 1e-3f);

                cyphys::PhysicsWorldConfig zeroG{};
                zeroG.workerThreads = 1;
                zeroG.gravity = {0.0f, 0.0f, 0.0f};
                cyphys::PhysicsWorld w(zeroG);
                cyphys::JointManager jm(w);
                cyphys::SkeletalPhysicsInstance inst(w, jm);
                CHECK(inst.instantiate(skel.value, cyphys::WorldTransform::identity(), cyphys::SkeletalBodyMode::PhysicalAnimation));
                std::vector<cyphys::WorldTransform> bindPose = {bones[0].bindWorldTransform, bones[1].bindWorldTransform};
                for (int f = 0; f < 120; ++f) {
                    inst.syncFromAnimationPose(bindPose, 1.0f / 60.0f);
                    w.step(1.0f / 60.0f);
                }
                CHECK(inst.isFinite());
                std::vector<cyphys::WorldTransform> now;
                inst.readBackBoneTransforms(now);
                CHECK(now.size() == 2);
                if (now.size() == 2) {
                    for (size_t i = 0; i < 2; ++i) {
                        const float dPos = static_cast<float>((now[i].position - bindPose[i].position).length());
                        const float dRot = quatAngle(now[i].rotation, bindPose[i].rotation);
                        CHECK(dPos < 0.02f);
                        CHECK(dRot < 0.05f);
                        if (dPos >= 0.02f || dRot >= 0.05f) {
                            std::cerr << "  bone " << i << " drifted: dPos=" << dPos << " dRot=" << dRot << "\n";
                        }
                    }
                }
            }
        }

        // 7b. Rig authored in centimetres (root scale 0.01): pivots, anchors and shapes in metres.
        {
            const Trs rootLocal{cyphys::Quat::identity(), 0.01f, {0.0f, 1.0f, 0.0f}};
            const Trs childLocal{cyphys::Quat::identity(), 1.0f, {0.0f, 100.0f, 0.0f}}; // 100 cm
            // Boxes authored in cm in bone space: center 30 cm above the pivot, 20 x 50 x 20 cm.
            const auto rig = buildRig(rootLocal, childLocal, {0.0f, 30.0f, 0.0f}, {10.0f, 25.0f, 10.0f});
            cyphys::bridge::CyprismeSkeletalCookOptions hullOpts{};
            hullOpts.shapeMode = cyphys::bridge::SkeletalBoneShapeMode::PerBoneConvexHull;
            auto skel = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(rig, hullOpts);
            CHECK(skel.ok());
            if (skel.ok()) {
                const auto& bones = skel.value.bones;
                CHECK((bones[1].bindWorldTransform.position - cyphys::WorldPos{0.0, 2.0, 0.0}).length() < 1e-4);
                CHECK((bones[1].parentAnchor.position - cyphys::Vec3{0.0f, 1.0f, 0.0f}).length() < 1e-4f);
                CHECK(bones[1].shape && bones[1].shape->type() == cyphys::ShapeType::ConvexHull);
                if (bones[1].shape && bones[1].shape->type() == cyphys::ShapeType::ConvexHull) {
                    const auto& h = static_cast<const cyphys::ConvexHullShape&>(*bones[1].shape);
                    CHECK(std::fabs(h.volume() - 0.02f) < 1e-3f); // 0.2 x 0.5 x 0.2 m
                    const auto b = h.localBounds();
                    CHECK(std::fabs(b.min.y - 0.05f) < 1e-3f && std::fabs(b.max.y - 0.55f) < 1e-3f);
                }
            }
            auto capSkel = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(rig);
            CHECK(capSkel.ok());
            if (capSkel.ok()) {
                const auto& cap = static_cast<const cyphys::CapsuleShape&>(*capSkel.value.bones[0].shape);
                CHECK(std::fabs(cap.radius() - 0.1f) < 1e-3f);
                CHECK(std::fabs(capSkel.value.bones[0].shapeLocalOffset.position.y - 0.3f) < 1e-3f);
            }

            // 7c. Non-uniform scale and cyclic hierarchies are rejected with a clear error.
            auto stretched = rig;
            stretched.skeletal.bones[0].bindLocalMatrix.m[5] *= 2.0f;
            auto bad = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(stretched);
            CHECK(!bad.ok() && bad.status.code == cyphys::StatusCode::InvalidArgument);
            auto cyclic = rig;
            cyclic.skeletal.bones[0].parentIndex = 1;
            auto loop = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(cyclic);
            CHECK(!loop.ok() && loop.status.code == cyphys::StatusCode::InvalidArgument);
        }

        // 7d. Deformable page cooker produces the vertex layout the refit requires.
        {
            const Trs rootLocal{cyphys::Quat::identity(), 1.0f, {0.0f, 1.0f, 0.0f}};
            const Trs childLocal{cyphys::Quat::identity(), 1.0f, {0.0f, 1.0f, 0.0f}};
            const auto rig = buildRig(rootLocal, childLocal, {0.0f, 0.0f, 0.0f}, {0.25f, 0.25f, 0.25f});
            CHECK(!rig.pages.empty());
            if (!rig.pages.empty()) {
                const auto& page = rig.pages[0];
                auto mesh = cyphys::bridge::cookDeformableMeshFromCyprismePage(rig, page);
                CHECK(mesh.ok());
                if (mesh.ok()) {
                    CHECK(mesh.value->vertices().size() == page.vertexCount);
                    const std::vector<cyprisme::Mat4> lift = {
                        makeTRS(cyphys::Quat::identity(), 1.0f, {0.0f, 4.0f, 0.0f}),
                        makeTRS(cyphys::Quat::identity(), 1.0f, {0.0f, 4.0f, 0.0f}),
                    };
                    std::vector<cyphys::Vec3> scratch;
                    CHECK(cyphys::bridge::tryRefitDeformableMeshFromCyprismePage(rig, page, lift, *mesh.value, scratch).ok());
                    cyphys::LocalRayHit hit{};
                    CHECK(mesh.value->raycastLocal({0.0f, 6.0f, -3.0f}, {0.0f, 0.0f, 1.0f}, 6.0f, hit));
                    CHECK(hit.t > 2.7f && hit.t < 2.8f);
                }
                // A mesh with another vertex layout is rejected with a descriptive status.
                cyphys::cook::MeshInput other;
                other.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}};
                other.indices = {0, 1, 2};
                auto wrong = cyphys::cook::cookTriangleMesh(other).value;
                std::vector<cyphys::Vec3> scratch;
                const auto st = cyphys::bridge::tryRefitDeformableMeshFromCyprismePage(rig, page, {}, *wrong, scratch);
                CHECK(!st.ok() && st.code == cyphys::StatusCode::InvalidArgument && !st.message.empty());
            }
        }
    }

    if (gFailures == 0) {
        std::cout << "[PASS] CyprismeBridgeRegression (extractCollisionSource + extractVisibilityGeometry + UserChunks + AlphaTest UV0 + Skeletal + BVH Refit)\n";
        return 0;
    }
    return 1;
}
