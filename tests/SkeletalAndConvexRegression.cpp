#include "cyphys/Cyphys.h"

#include <cmath>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] SkeletalAndConvexRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

void appendBoxMesh(
    std::vector<cyskalyr::Vec3>& verts,
    std::vector<uint32_t>& indices,
    const cyskalyr::Vec3& c,
    const cyskalyr::Vec3& he) {
    const uint32_t b = static_cast<uint32_t>(verts.size());
    const float sx[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
    const float sy[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
    const float sz[8] = {-1, -1, -1, -1, 1, 1, 1, 1};
    for (int i = 0; i < 8; ++i) {
        verts.push_back({c.x + sx[i] * he.x, c.y + sy[i] * he.y, c.z + sz[i] * he.z});
    }
    const uint32_t tris[36] = {
        0, 2, 1, 0, 3, 2, // -Z
        4, 5, 6, 4, 6, 7, // +Z
        0, 1, 5, 0, 5, 4, // -Y
        2, 3, 7, 2, 7, 6, // +Y
        0, 4, 7, 0, 7, 3, // -X
        1, 2, 6, 1, 6, 5, // +X
    };
    for (uint32_t idx : tris) indices.push_back(b + idx);
}

} // namespace

int main() {
    // 1. Coplanar face merging (box hull -> 6 clean quad faces) + ConvexHull-vs-ConvexHull 4-pt polygon clipping!
    {
        std::vector<cyskalyr::Vec3> pts;
        for (int sx : {-1, 1})
            for (int sy : {-1, 1})
                for (int sz : {-1, 1})
                    pts.push_back({sx * 50.0f, sy * 50.0f, sz * 50.0f});

        auto hullRes = cyphys::cook::cookConvexHull(pts);
        CHECK(hullRes.ok());
        const auto& hull = *hullRes.value;
        CHECK(hull.vertices().size() == 8);
        CHECK(hull.faces().size() == 6); // 12 triangles cleanly merged into 6 quad faces!
        CHECK(cyskalyr::abs(hull.volume() - 1.0e6f) < 1e3f);

        std::vector<cyphys::ContactManifold> manifolds;
        cyphys::collideShapes(
            hull, cyskalyr::RigidTransform{{0, 0, 0}, cyskalyr::Quat::identity()},
            hull, cyskalyr::RigidTransform{{0, 0, 95.0f}, cyskalyr::Quat::identity()},
            0.0f, manifolds);
        CHECK(!manifolds.empty());
        CHECK(manifolds[0].pointCount == 4); // Exact 4-point Sutherland-Hodgman face clipping!
    }

    // 2. Concavity-driven Convex Decomposition (convex cube stays 1 hull; concave L-shape splits cleanly!)
    {
        std::vector<cyskalyr::Vec3> cubeV;
        std::vector<uint32_t> cubeI;
        appendBoxMesh(cubeV, cubeI, {0, 0, 0}, {100, 100, 100});
        auto cubeDecomp = cyphys::cook::decomposeConvex(cubeV, cubeI);
        CHECK(cubeDecomp.ok());
        CHECK(cubeDecomp.value->children().size() == 1); // Already convex -> zero unnecessary splits!

        // L-shaped concave mesh: vertical pillar [-50..50, -200..-100, 100..400] + horizontal base [-50..50, -200..200, 0..100]
        std::vector<cyskalyr::Vec3> lVerts;
        std::vector<uint32_t> lIndices;
        appendBoxMesh(lVerts, lIndices, {0.0f, -150.0f, 250.0f}, {50.0f, 50.0f, 150.0f});
        appendBoxMesh(lVerts, lIndices, {0.0f, 0.0f, 50.0f}, {50.0f, 200.0f, 50.0f});
        cyphys::cook::ConvexDecompositionParams dp{};
        dp.maxHulls = 8;
        dp.maxConcavity = 0.02f;
        dp.splitByConcavity = true;
        auto lDecomp = cyphys::cook::decomposeConvex(lVerts, lIndices, dp);
        CHECK(lDecomp.ok());
        CHECK(lDecomp.value->children().size() >= 2);
        // Ray through the empty concave pocket (y=+100, z=+250) must MISS the decomposed L-shape!
        cyphys::LocalRayHit pocketHit{};
        CHECK(!lDecomp.value->raycastLocal({-500.0f, 100.0f, 250.0f}, {1.0f, 0.0f, 0.0f}, 1000.0f, pocketHit));
        // Ray through the solid pillar (y=-150, z=+250) must HIT!
        CHECK(lDecomp.value->raycastLocal({-500.0f, -150.0f, 250.0f}, {1.0f, 0.0f, 0.0f}, 1000.0f, pocketHit));
    }

    // 3. Real-time zero-alloc BVH4 & BVH8 refit on deformable TriangleMeshShape
    {
        cyphys::cook::MeshInput quad;
        quad.vertices = {{-200, -200, 0}, {-200, 200, 0}, {200, -200, 0}, {200, 200, 0}};
        quad.indices = {0, 2, 1, 1, 2, 3};
        auto mesh = cyphys::cook::cookTriangleMesh(quad).value;

        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);
        cyphys::BodyDesc bd;
        bd.motionType = cyphys::MotionType::Static;
        bd.shape = mesh;
        bd.complexShape = mesh;
        auto body = world.createBody(bd);

        // Before refit: quad at Z=0 -> ray from Z=1000 down hits at dist=1000
        cyphys::QueryFilter qf{};
        qf.complexity = cyphys::QueryComplexity::Complex;
        cyphys::RaycastHit h1{};
        CHECK(world.queries().raycast({0.0, 0.0, 1000.0}, {0.0f, 0.0f, -1.0f}, 1500.0f, qf, h1));
        CHECK(cyskalyr::abs(h1.distance - 1000.0f) < 1e-2f);

        // Deform vertices in-place to Z=+350 and refit BVH8 + BVH4!
        std::vector<cyskalyr::Vec3> deformed = {{-200, -200, 350.0f}, {-200, 200, 350.0f}, {200, -200, 350.0f}, {200, 200, 350.0f}};
        CHECK(mesh->refitVertices(deformed));
        world.notifyShapeBoundsChanged(body);

        cyphys::RaycastHit h2{};
        CHECK(world.queries().raycast({0.0, 0.0, 1000.0}, {0.0f, 0.0f, -1.0f}, 1500.0f, qf, h2));
        CHECK(cyskalyr::abs(h2.distance - 650.0f) < 1e-2f);

        cyphys::LocalRayHit h4{};
        CHECK(mesh->raycastBvh4Local({0.0f, 0.0f, 1000.0f}, {0.0f, 0.0f, -1.0f}, 1500.0f, h4));
        CHECK(cyskalyr::abs(h4.t - 650.0f) < 1e-2f);
    }

    // 4. SkeletalPhysicsInstance: Kinematic animated hitboxes -> Partial Ragdoll -> Full Ragdoll with momentum!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{4000.0f, 4000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        (void)world.createBody(floorDesc);

        // Joint frames: twist axis (frame X) along the bone's +Y (right), swing axes along its +Z and +X.
        const cyskalyr::Quat jointFrame{0.5f, 0.5f, 0.5f, 0.5f};

        cyphys::SkeletalPhysicsAsset skelAsset;
        skelAsset.bones.resize(3);
        skelAsset.bones[0].name = "Pelvis";
        skelAsset.bones[0].parentIndex = -1;
        skelAsset.bones[0].shape = std::make_shared<cyphys::CapsuleShape>(20.0f, 25.0f);
        skelAsset.bones[0].bindWorldTransform.translation = {0.0, 0.0, 120.0};
        skelAsset.bones[0].mass = 18.0f;
        skelAsset.bones[0].hitboxTag = 10;

        skelAsset.bones[1].name = "Chest";
        skelAsset.bones[1].parentIndex = 0;
        skelAsset.bones[1].shape = std::make_shared<cyphys::CapsuleShape>(20.0f, 25.0f);
        skelAsset.bones[1].bindWorldTransform.translation = {0.0, 0.0, 180.0};
        skelAsset.bones[1].parentAnchor = {{0.0f, 0.0f, 30.0f}, jointFrame};
        skelAsset.bones[1].childAnchor = {{0.0f, 0.0f, -30.0f}, jointFrame};
        skelAsset.bones[1].mass = 15.0f;
        skelAsset.bones[1].hitboxTag = 20;

        skelAsset.bones[2].name = "Head";
        skelAsset.bones[2].parentIndex = 1;
        skelAsset.bones[2].shape = std::make_shared<cyphys::SphereShape>(18.0f);
        skelAsset.bones[2].bindWorldTransform.translation = {0.0, 0.0, 235.0};
        skelAsset.bones[2].parentAnchor = {{0.0f, 0.0f, 35.0f}, jointFrame};
        skelAsset.bones[2].childAnchor = {{0.0f, 0.0f, -20.0f}, jointFrame};
        skelAsset.bones[2].mass = 5.0f;
        skelAsset.bones[2].hitboxTag = 99; // Headshot tag!

        cyphys::SkeletalPhysicsInstance skel(world, joints);
        CHECK(skel.instantiate(skelAsset, cyskalyr::WorldRigidTransform::identity(), cyphys::SkeletalBodyMode::Kinematic));

        // Animate skeleton running at +600 cm/s along Y for 10 frames in Kinematic mode
        constexpr float dt = 1.0f / 60.0f;
        std::vector<cyskalyr::WorldRigidTransform> animPose(3);
        for (int f = 1; f <= 10; ++f) {
            const double y = static_cast<double>(f) * 600.0 * static_cast<double>(dt);
            animPose[0] = {{0.0, y, 120.0}, cyskalyr::Quat::identity()};
            animPose[1] = {{0.0, y, 180.0}, cyskalyr::Quat::identity()};
            animPose[2] = {{0.0, y, 235.0}, cyskalyr::Quat::identity()};
            skel.syncFromAnimationPose(animPose, dt);
            world.step(dt);
        }

        // Raycast at animated Head hitbox position (y = 100, z = 235) -> must identify Head bone & tag 99!
        cyphys::QueryFilter qHitbox{};
        qHitbox.complexity = cyphys::QueryComplexity::Simple;
        cyphys::RaycastHit headHit{};
        CHECK(world.queries().raycast({-300.0, 100.0, 235.0}, {1.0f, 0.0f, 0.0f}, 600.0f, qHitbox, headHit));
        const int32_t hitBoneIdx = skel.findBoneByBody(headHit.bodyId);
        CHECK(hitBoneIdx == 2);
        CHECK(skel.boneHitboxTag(static_cast<size_t>(hitBoneIdx)) == 99);

        // Partial ragdoll: switch upper body (Chest + Head) to PhysicalAnimation while Pelvis stays Kinematic!
        skel.setBranchMode(1, cyphys::SkeletalBodyMode::PhysicalAnimation);
        CHECK(skel.boneMode(0) == cyphys::SkeletalBodyMode::Kinematic);
        CHECK(skel.boneMode(1) == cyphys::SkeletalBodyMode::PhysicalAnimation);
        CHECK(skel.boneMode(2) == cyphys::SkeletalBodyMode::PhysicalAnimation);

        // Switch full skeleton to Dynamic limp ragdoll -> must inherit ~600 cm/s Y momentum!
        skel.setMode(cyphys::SkeletalBodyMode::Dynamic);
        const float pelvisVyAtSwitch = world.getBodyLinearVelocity(skel.boneBody(0)).y;
        CHECK(pelvisVyAtSwitch > 500.0f && pelvisVyAtSwitch < 700.0f);

        for (int f = 0; f < 60; ++f) {
            world.step(dt);
        }
        CHECK(skel.isFinite());
        std::vector<cyskalyr::WorldRigidTransform> readBack;
        skel.readBackBoneTransforms(readBack);
        CHECK(readBack.size() == 3);
        CHECK(readBack[0].translation.y > 150.0); // carried forward by inherited running momentum!
    }

    if (gFailures == 0) {
        std::cout << "[PASS] SkeletalAndConvexRegression\n";
        return 0;
    }
    return 1;
}
