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

// Cube corners (sign per axis) and outward-facing triangles (cross(b - a, c - a) points out of the cube).
constexpr float kCornerX[8] = {-1, -1, -1, -1, 1, 1, 1, 1};
constexpr float kCornerY[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
constexpr float kCornerZ[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
constexpr uint32_t kCubeTriangles[36] = {
    0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7,
    0, 1, 5, 0, 5, 4, 2, 3, 7, 2, 7, 6,
    0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5,
};

// Builds a real Cyprisme RawMesh (cm, Z up) with:
//  - Material 0 (DefaultOpaque): solid ground quad at Z=0, X=[-200,200], Y=[-200,200]
//  - Material 1 (AlphaTested | BlocksVisibility | BlocksCollision): canopy quad at Z=200, X=[-200,200], Y=[-200,200], UV [0..1]
//  - Material 2 (RenderOnly | BlocksVisibility): decorative hologram at Z=400 (must be excluded from Complex collision!)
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

    // u runs along +Y, v along +X; front faces point up (+Z).
    auto addQuad = [&](float z, cyprisme::u16 matId) {
        const uint32_t base = static_cast<uint32_t>(raw.positions.size());
        raw.positions.push_back({-200.0f, -200.0f, z});
        raw.positions.push_back({-200.0f,  200.0f, z});
        raw.positions.push_back({ 200.0f, -200.0f, z});
        raw.positions.push_back({ 200.0f,  200.0f, z});
        for (int k = 0; k < 4; ++k) raw.normals.push_back({0.0f, 0.0f, 1.0f});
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
    addQuad(200.0f, 1);
    addQuad(400.0f, 2);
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
    //    The prop sits 50 km out on X and Y (large-world coordinates).
    cyphys::PhysicsWorldConfig worldCfg;
    worldCfg.workerThreads = 1;
    cyphys::PhysicsWorld world(worldCfg);

    constexpr double kPropX = -5.0e6;
    constexpr double kPropY = 5.0e6;
    cyphys::BodyDesc propDesc{};
    propDesc.motionType = cyphys::MotionType::Static;
    propDesc.transform.translation = cyphys::bridge::toCyphysWorldPos(cyskalyr::DVec3{kPropX, kPropY, 0.0});
    propDesc.shape = fromChunksRes.value.simpleShape;
    propDesc.complexShape = fromChunksRes.value.complexShape;
    propDesc.visibilityShape = fromChunksRes.value.visibilityShape;
    auto propBody = world.createBody(propDesc);
    CHECK(propBody.valid());

    const cyskalyr::DVec3 rayOrigin{kPropX, kPropY, 1000.0};
    const cyskalyr::Vec3 rayDown{0.0f, 0.0f, -1.0f};

    // 4a. Complex query must ignore RenderOnly quad at Z=400 and hit AlphaFoliage (BlocksCollision) at Z=200 (dist=800)!
    cyphys::QueryFilter qComplex{};
    qComplex.complexity = cyphys::QueryComplexity::Complex;
    cyphys::RaycastHit complexHit{};
    CHECK(world.queries().raycast(rayOrigin, rayDown, 2000.0f, qComplex, complexHit));
    CHECK(cyskalyr::abs(complexHit.distance - 800.0f) < 5.0f);

    // 4b. Visibility query with AlphaTest rejecting center UV (0.5, 0.5) on Material 1 (AlphaTested):
    //     RenderOnly has BlocksVisibility=true, so a ray from above would hit Z=400 first.
    //     The rays therefore start at Z=350 (between Z=400 and Z=200):
    //       - At center (u=0.5, v=0.5), AlphaTest rejects Material 1 (Z=200) -> passes straight through to OpaqueFloor at Z=0 (dist=350)!
    //       - At corner (x=+150, y=+150 -> u=0.875, v=0.875), AlphaTest accepts Material 1 -> stops at Z=200 (dist=150)!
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
    CHECK(world.queries().raycast({kPropX, kPropY, 350.0}, rayDown, 1000.0f, qVis, visCenterHit));
    CHECK(cyskalyr::abs(visCenterHit.distance - 350.0f) < 5.0f); // Passed through alpha hole at Z=200, hit solid Z=0!
    CHECK(visCenterHit.materialSlotId == 0);
    CHECK(alphaCallbackCalls > 0);

    cyphys::RaycastHit visCornerHit{};
    CHECK(world.queries().raycast({kPropX + 150.0, kPropY + 150.0, 350.0}, rayDown, 1000.0f, qVis, visCornerHit));
    CHECK(cyskalyr::abs(visCornerHit.distance - 150.0f) < 5.0f); // Hit solid leaf corner at Z=200!
    CHECK(visCornerHit.materialSlotId == 1);

    // 5. Dynamic sphere collides cleanly against Complex mesh cooked from CyprismeAsset!
    cyphys::BodyDesc ballDesc{};
    ballDesc.motionType = cyphys::MotionType::Dynamic;
    ballDesc.shape = std::make_shared<cyphys::SphereShape>(40.0f);
    ballDesc.transform.translation = {kPropX, kPropY, 300.0};
    auto ball = world.createBody(ballDesc);
    for (int f = 0; f < 90; ++f) {
        world.step(1.0f / 60.0f);
    }
    const auto ballPos = world.getBodyTransform(ball).translation;
    CHECK(cyskalyr::isFinite(ballPos));
    CHECK(ballPos.z > 220.0 && ballPos.z < 260.0); // Stopped on top of Z=200 mesh!

    // 6. Skeletal CyprismeAsset -> auto-generated SkeletalPhysicsAsset (Capsules & PerBoneConvexHulls) + Deformable BVH Refit!
    {
        cyprisme::RawMesh skelRaw{};
        skelRaw.materials.push_back(cyprisme::MaterialSlot{"Skin", cyprisme::SurfaceFlags::DefaultOpaque, 0.5f, 0});

        auto makeTranslation = [](float tx, float ty, float tz) {
            return cyskalyr::Mat4::fromTranslation({tx, ty, tz});
        };

        // 2-bone skeleton: Root at (0, 0, 100), Head at (0, 0, 200)
        cyprisme::SkeletonBone rootBone{};
        rootBone.name = "Root";
        rootBone.parentIndex = -1;
        rootBone.bindLocalMatrix = makeTranslation(0.0f, 0.0f, 100.0f);
        rootBone.inverseBindMatrix = makeTranslation(0.0f, 0.0f, -100.0f);

        cyprisme::SkeletonBone headBone{};
        headBone.name = "Head";
        headBone.parentIndex = 0;
        headBone.bindLocalMatrix = makeTranslation(0.0f, 0.0f, 100.0f); // relative to Root -> world (0, 0, 200)
        headBone.inverseBindMatrix = makeTranslation(0.0f, 0.0f, -200.0f);

        skelRaw.skeleton = {rootBone, headBone};

        auto addSkinnedBox = [&](float cz, float he, cyprisme::u16 boneIdx) {
            const uint32_t base = static_cast<uint32_t>(skelRaw.positions.size());
            for (int i = 0; i < 8; ++i) {
                skelRaw.positions.push_back({kCornerX[i] * he, kCornerY[i] * he, cz + kCornerZ[i] * he});
                skelRaw.normals.push_back({0, 0, 1});
                skelRaw.uv0.push_back({0, 0});
                skelRaw.skinBoneIndices.push_back({boneIdx, 0, 0, 0});
                skelRaw.skinBoneWeights.push_back({1.0f, 0.0f, 0.0f, 0.0f});
            }
            const uint32_t firstIdx = static_cast<uint32_t>(skelRaw.indices.size());
            for (uint32_t t : kCubeTriangles) skelRaw.indices.push_back(base + t);
            skelRaw.submeshes.push_back(cyprisme::RawSubmesh{0, firstIdx, 36});
        };
        addSkinnedBox(100.0f, 35.0f, 0);
        addSkinnedBox(200.0f, 25.0f, 1);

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
        CHECK(skelInst.instantiate(hullSkelRes.value, cyskalyr::WorldRigidTransform::identity(), cyphys::SkeletalBodyMode::Dynamic));
        for (int f = 0; f < 30; ++f) skelWorld.step(1.0f / 60.0f);
        CHECK(skelInst.isFinite());

        // 6c. Real-time Deformable TriangleMesh BVH8 Refit from Cyprisme CPU skinning!
        CHECK(!skelCyAsset.pages.empty());
        const auto& page = skelCyAsset.pages[0];
        cyphys::cook::MeshInput pageMeshIn;
        pageMeshIn.vertices.resize(page.vertexCount);
        for (uint32_t v = 0; v < page.vertexCount; ++v) {
            pageMeshIn.vertices[v] = skelCyAsset.decodePosition(page, v);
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

        // Skinning matrices lifting both bones +400 cm in Z
        const std::vector<cyskalyr::Mat4> liftSkin = {
            makeTranslation(0.0f, 0.0f, 400.0f),
            makeTranslation(0.0f, 0.0f, 400.0f),
        };
        std::vector<cyskalyr::Vec3> scratchDef;
        std::vector<cyskalyr::Vec3> scratchCy;
        CHECK(cyphys::bridge::refitDeformableMeshFromCyprismePage(
            skelCyAsset, page, liftSkin, *deformableMesh, scratchDef, scratchCy));

        // Raycast forward at Z = 600 (lifted Head box center) must hit the refitted BVH8!
        cyphys::LocalRayHit liftedHit{};
        CHECK(deformableMesh->raycastLocal({-300.0f, 0.0f, 600.0f}, {1.0f, 0.0f, 0.0f}, 600.0f, liftedHit));
        CHECK(liftedHit.t > 250.0f && liftedHit.t < 300.0f);
    }

    // 7. Audit fixes: non-identity bind rotations (drive convention), scaled rigs, invalid hierarchies,
    //    deformable page cooker compatible with the refit.
    {
        // TRS matrix (uniform scale); the Trs helpers below compose and invert it exactly.
        auto makeTRS = [](const cyskalyr::Quat& q, float s, const cyskalyr::Vec3& t) {
            return cyskalyr::Mat4::fromTRS(t, q, cyskalyr::Vec3{s, s, s});
        };
        struct Trs { cyskalyr::Quat q; float s; cyskalyr::Vec3 t; };
        auto compose = [](const Trs& a, const Trs& b) {
            return Trs{cyskalyr::normalizeOr(a.q * b.q, cyskalyr::Quat::identity(), 1e-6f), a.s * b.s, a.t + cyskalyr::rotate(a.q, b.t * a.s)};
        };
        auto inverse = [](const Trs& a) {
            const cyskalyr::Quat qi = cyskalyr::conjugate(a.q);
            return Trs{qi, 1.0f / a.s, cyskalyr::rotate(qi, a.t) * (-1.0f / a.s)};
        };
        auto applyTrs = [](const Trs& a, const cyskalyr::Vec3& p) { return a.t + cyskalyr::rotate(a.q, p * a.s); };
        auto quatAngle = [](const cyskalyr::Quat& a, const cyskalyr::Quat& b) {
            const float d = std::fabs(a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w);
            return 2.0f * cyskalyr::acos(cyskalyr::clamp(d, -1.0f, 1.0f));
        };

        // Builds a 2-bone skinned RawMesh: one box per bone, authored in the bone's local frame
        // (local units) and transformed to model space through the bone's bind world TRS.
        auto buildRig = [&](const Trs& rootLocal, const Trs& childLocal,
                            const cyskalyr::Vec3& boxCenterLocal, const cyskalyr::Vec3& boxHalfLocal) {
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
                for (int i = 0; i < 8; ++i) {
                    const cyskalyr::Vec3 lp = boxCenterLocal
                        + cyskalyr::Vec3{kCornerX[i] * boxHalfLocal.x, kCornerY[i] * boxHalfLocal.y, kCornerZ[i] * boxHalfLocal.z};
                    raw.positions.push_back(applyTrs(worlds[bone], lp));
                    raw.normals.push_back({0, 0, 1});
                    raw.uv0.push_back({0, 0});
                    raw.skinBoneIndices.push_back({bone, 0, 0, 0});
                    raw.skinBoneWeights.push_back({1.0f, 0.0f, 0.0f, 0.0f});
                }
                const uint32_t firstIdx = static_cast<uint32_t>(raw.indices.size());
                for (uint32_t t : kCubeTriangles) raw.indices.push_back(base + t);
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
            const Trs rootLocal{cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitX(), 0.5f), 1.0f, {0.0f, 0.0f, 100.0f}};
            const Trs childLocal{cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitY(), 1.0f), 1.0f, {0.0f, 0.0f, 80.0f}};
            const auto rig = buildRig(rootLocal, childLocal, {0.0f, 0.0f, 35.0f}, {8.0f, 8.0f, 30.0f});
            auto skel = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(rig);
            CHECK(skel.ok());
            if (skel.ok()) {
                const auto& bones = skel.value.bones;
                CHECK(bones.size() == 2);
                // Anchor convention: parentAnchor.rotation = R_bind, childAnchor = identity.
                CHECK(quatAngle(bones[1].parentAnchor.rotation, childLocal.q) < 1e-3f);
                CHECK(cyskalyr::length(bones[1].parentAnchor.translation - childLocal.t) < 1e-2f);
                CHECK(quatAngle(bones[1].childAnchor.rotation, cyskalyr::Quat::identity()) < 1e-6f);
                CHECK(quatAngle(bones[1].bindWorldTransform.rotation, cyskalyr::normalizeOr(rootLocal.q * childLocal.q, cyskalyr::Quat::identity(), 1e-6f)) < 1e-3f);

                cyphys::PhysicsWorldConfig zeroG{};
                zeroG.workerThreads = 1;
                zeroG.gravity = {0.0f, 0.0f, 0.0f};
                cyphys::PhysicsWorld w(zeroG);
                cyphys::JointManager jm(w);
                cyphys::SkeletalPhysicsInstance inst(w, jm);
                CHECK(inst.instantiate(skel.value, cyskalyr::WorldRigidTransform::identity(), cyphys::SkeletalBodyMode::PhysicalAnimation));
                std::vector<cyskalyr::WorldRigidTransform> bindPose = {bones[0].bindWorldTransform, bones[1].bindWorldTransform};
                for (int f = 0; f < 120; ++f) {
                    inst.syncFromAnimationPose(bindPose, 1.0f / 60.0f);
                    w.step(1.0f / 60.0f);
                }
                CHECK(inst.isFinite());
                std::vector<cyskalyr::WorldRigidTransform> now;
                inst.readBackBoneTransforms(now);
                CHECK(now.size() == 2);
                if (now.size() == 2) {
                    for (size_t i = 0; i < 2; ++i) {
                        const float dPos = static_cast<float>(cyskalyr::length(now[i].translation - bindPose[i].translation));
                        const float dRot = quatAngle(now[i].rotation, bindPose[i].rotation);
                        CHECK(dPos < 2.0f);
                        CHECK(dRot < 0.05f);
                        if (dPos >= 2.0f || dRot >= 0.05f) {
                            std::cerr << "  bone " << i << " drifted: dPos=" << dPos << " cm, dRot=" << dRot << "\n";
                        }
                    }
                }
            }
        }

        // 7b. Rig authored in a unit 100 times smaller than the world's (root scale 0.01): pivots,
        //     anchors and shapes come out in world units (cm).
        {
            const Trs rootLocal{cyskalyr::Quat::identity(), 0.01f, {0.0f, 0.0f, 100.0f}};
            const Trs childLocal{cyskalyr::Quat::identity(), 1.0f, {0.0f, 0.0f, 10000.0f}}; // 100 cm
            // Boxes authored in rig units in bone space: center 30 cm above the pivot, 20 x 20 x 50 cm.
            const auto rig = buildRig(rootLocal, childLocal, {0.0f, 0.0f, 3000.0f}, {1000.0f, 1000.0f, 2500.0f});
            cyphys::bridge::CyprismeSkeletalCookOptions hullOpts{};
            hullOpts.shapeMode = cyphys::bridge::SkeletalBoneShapeMode::PerBoneConvexHull;
            auto skel = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(rig, hullOpts);
            CHECK(skel.ok());
            if (skel.ok()) {
                const auto& bones = skel.value.bones;
                CHECK(cyskalyr::length(bones[1].bindWorldTransform.translation - cyskalyr::DVec3{0.0, 0.0, 200.0}) < 1e-2);
                CHECK(cyskalyr::length(bones[1].parentAnchor.translation - cyskalyr::Vec3{0.0f, 0.0f, 100.0f}) < 1e-2f);
                CHECK(bones[1].shape && bones[1].shape->type() == cyphys::ShapeType::ConvexHull);
                if (bones[1].shape && bones[1].shape->type() == cyphys::ShapeType::ConvexHull) {
                    const auto& h = static_cast<const cyphys::ConvexHullShape&>(*bones[1].shape);
                    CHECK(std::fabs(h.volume() - 2.0e4f) < 1.0e3f); // 20 x 20 x 50 cm
                    const auto b = h.localBounds();
                    CHECK(std::fabs(b.lower.z - 5.0f) < 0.1f && std::fabs(b.upper.z - 55.0f) < 0.1f);
                }
            }
            auto capSkel = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(rig);
            CHECK(capSkel.ok());
            if (capSkel.ok()) {
                const auto& cap = static_cast<const cyphys::CapsuleShape&>(*capSkel.value.bones[0].shape);
                CHECK(std::fabs(cap.radius() - 10.0f) < 0.1f);
                CHECK(std::fabs(capSkel.value.bones[0].shapeLocalOffset.translation.z - 30.0f) < 0.1f);
            }

            // 7c. Non-uniform scale and cyclic hierarchies are rejected with a clear error.
            auto stretched = rig;
            stretched.skeletal.bones[0].bindLocalMatrix.c2.z *= 2.0f;
            auto bad = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(stretched);
            CHECK(!bad.ok() && bad.status.code == cyphys::StatusCode::InvalidArgument);
            auto cyclic = rig;
            cyclic.skeletal.bones[0].parentIndex = 1;
            auto loop = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(cyclic);
            CHECK(!loop.ok() && loop.status.code == cyphys::StatusCode::InvalidArgument);
        }

        // 7d. Deformable page cooker produces the vertex layout the refit requires.
        {
            const Trs rootLocal{cyskalyr::Quat::identity(), 1.0f, {0.0f, 0.0f, 100.0f}};
            const Trs childLocal{cyskalyr::Quat::identity(), 1.0f, {0.0f, 0.0f, 100.0f}};
            const auto rig = buildRig(rootLocal, childLocal, {0.0f, 0.0f, 0.0f}, {25.0f, 25.0f, 25.0f});
            CHECK(!rig.pages.empty());
            if (!rig.pages.empty()) {
                const auto& page = rig.pages[0];
                auto mesh = cyphys::bridge::cookDeformableMeshFromCyprismePage(rig, page);
                CHECK(mesh.ok());
                if (mesh.ok()) {
                    CHECK(mesh.value->vertices().size() == page.vertexCount);
                    const std::vector<cyskalyr::Mat4> lift = {
                        makeTRS(cyskalyr::Quat::identity(), 1.0f, {0.0f, 0.0f, 400.0f}),
                        makeTRS(cyskalyr::Quat::identity(), 1.0f, {0.0f, 0.0f, 400.0f}),
                    };
                    std::vector<cyskalyr::Vec3> scratch;
                    CHECK(cyphys::bridge::tryRefitDeformableMeshFromCyprismePage(rig, page, lift, *mesh.value, scratch).ok());
                    cyphys::LocalRayHit hit{};
                    CHECK(mesh.value->raycastLocal({-300.0f, 0.0f, 600.0f}, {1.0f, 0.0f, 0.0f}, 600.0f, hit));
                    CHECK(hit.t > 270.0f && hit.t < 280.0f);
                }
                // A mesh with another vertex layout is rejected with a descriptive status.
                cyphys::cook::MeshInput other;
                other.vertices = {{0, 0, 0}, {0, 100, 0}, {100, 0, 0}};
                other.indices = {0, 1, 2};
                auto wrong = cyphys::cook::cookTriangleMesh(other).value;
                std::vector<cyskalyr::Vec3> scratch;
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
