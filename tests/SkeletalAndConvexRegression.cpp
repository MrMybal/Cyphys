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
    std::vector<cyphys::Vec3>& verts,
    std::vector<uint32_t>& indices,
    const cyphys::Vec3& c,
    const cyphys::Vec3& he) {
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
        std::vector<cyphys::Vec3> pts;
        for (int sx : {-1, 1})
            for (int sy : {-1, 1})
                for (int sz : {-1, 1})
                    pts.push_back({sx * 0.5f, sy * 0.5f, sz * 0.5f});

        auto hullRes = cyphys::cook::cookConvexHull(pts);
        CHECK(hullRes.ok());
        const auto& hull = *hullRes.value;
        CHECK(hull.vertices().size() == 8);
        CHECK(hull.faces().size() == 6); // 12 triangles cleanly merged into 6 quad faces!
        CHECK(cyphys::math::abs(hull.volume() - 1.0f) < 1e-3f);

        std::vector<cyphys::ContactManifold> manifolds;
        cyphys::collideShapes(
            hull, cyphys::Transform{{0, 0, 0}, cyphys::Quat::identity()},
            hull, cyphys::Transform{{0, 0.95f, 0}, cyphys::Quat::identity()},
            0.0f, manifolds);
        CHECK(!manifolds.empty());
        CHECK(manifolds[0].pointCount == 4); // Exact 4-point Sutherland-Hodgman face clipping!
    }

    // 2. Concavity-driven Convex Decomposition (convex cube stays 1 hull; concave L-shape splits cleanly!)
    {
        std::vector<cyphys::Vec3> cubeV;
        std::vector<uint32_t> cubeI;
        appendBoxMesh(cubeV, cubeI, {0, 0, 0}, {1, 1, 1});
        auto cubeDecomp = cyphys::cook::decomposeConvex(cubeV, cubeI);
        CHECK(cubeDecomp.ok());
        CHECK(cubeDecomp.value->children().size() == 1); // Already convex -> zero unnecessary splits!

        // L-shaped concave mesh: vertical pillar [-2..-1, 0..4, -0.5..0.5] + horizontal base [-2..2, 0..1, -0.5..0.5]
        std::vector<cyphys::Vec3> lVerts;
        std::vector<uint32_t> lIndices;
        appendBoxMesh(lVerts, lIndices, {-1.5f, 2.5f, 0.0f}, {0.5f, 1.5f, 0.5f});
        appendBoxMesh(lVerts, lIndices, {0.0f, 0.5f, 0.0f}, {2.0f, 0.5f, 0.5f});
        cyphys::cook::ConvexDecompositionParams dp{};
        dp.maxHulls = 8;
        dp.maxConcavity = 0.02f;
        dp.splitByConcavity = true;
        auto lDecomp = cyphys::cook::decomposeConvex(lVerts, lIndices, dp);
        CHECK(lDecomp.ok());
        CHECK(lDecomp.value->children().size() >= 2);
        // Ray through the empty concave pocket (x=+1.0, y=+2.5) must MISS the decomposed L-shape!
        cyphys::LocalRayHit pocketHit{};
        CHECK(!lDecomp.value->raycastLocal({1.0f, 2.5f, -5.0f}, {0.0f, 0.0f, 1.0f}, 10.0f, pocketHit));
        // Ray through the solid pillar (x=-1.5, y=+2.5) must HIT!
        CHECK(lDecomp.value->raycastLocal({-1.5f, 2.5f, -5.0f}, {0.0f, 0.0f, 1.0f}, 10.0f, pocketHit));
    }

    // 3. Real-time zero-alloc BVH4 & BVH8 refit on deformable TriangleMeshShape
    {
        cyphys::cook::MeshInput quad;
        quad.vertices = {{-2, 0, -2}, {2, 0, -2}, {-2, 0, 2}, {2, 0, 2}};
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

        // Before refit: quad at Y=0 -> ray from Y=10 down hits at dist=10
        cyphys::QueryFilter qf{};
        qf.complexity = cyphys::QueryComplexity::Complex;
        cyphys::RaycastHit h1{};
        CHECK(world.queries().raycast({0.0, 10.0, 0.0}, {0.0f, -1.0f, 0.0f}, 15.0f, qf, h1));
        CHECK(cyphys::math::abs(h1.distance - 10.0f) < 1e-4f);

        // Deform vertices in-place to Y=+3.5 and refit BVH8 + BVH4!
        std::vector<cyphys::Vec3> deformed = {{-2, 3.5f, -2}, {2, 3.5f, -2}, {-2, 3.5f, 2}, {2, 3.5f, 2}};
        CHECK(mesh->refitVertices(deformed));
        world.notifyShapeBoundsChanged(body);

        cyphys::RaycastHit h2{};
        CHECK(world.queries().raycast({0.0, 10.0, 0.0}, {0.0f, -1.0f, 0.0f}, 15.0f, qf, h2));
        CHECK(cyphys::math::abs(h2.distance - 6.5f) < 1e-4f);

        cyphys::LocalRayHit h4{};
        CHECK(mesh->raycastBvh4Local({0.0f, 10.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, 15.0f, h4));
        CHECK(cyphys::math::abs(h4.t - 6.5f) < 1e-4f);
    }

    // 4. SkeletalPhysicsInstance: Kinematic animated hitboxes -> Partial Ragdoll -> Full Ragdoll with momentum!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{40.0f, 1.0f, 40.0f});
        floorDesc.transform.position = {0.0, -1.0, 0.0};
        (void)world.createBody(floorDesc);

        cyphys::SkeletalPhysicsAsset skelAsset;
        skelAsset.bones.resize(3);
        skelAsset.bones[0].name = "Pelvis";
        skelAsset.bones[0].parentIndex = -1;
        skelAsset.bones[0].shape = std::make_shared<cyphys::CapsuleShape>(0.2f, 0.25f);
        skelAsset.bones[0].bindWorldTransform.position = {0.0, 1.2, 0.0};
        skelAsset.bones[0].mass = 18.0f;
        skelAsset.bones[0].hitboxTag = 10;

        skelAsset.bones[1].name = "Chest";
        skelAsset.bones[1].parentIndex = 0;
        skelAsset.bones[1].shape = std::make_shared<cyphys::CapsuleShape>(0.2f, 0.25f);
        skelAsset.bones[1].bindWorldTransform.position = {0.0, 1.8, 0.0};
        skelAsset.bones[1].parentAnchor.position = {0.0f, 0.3f, 0.0f};
        skelAsset.bones[1].childAnchor.position = {0.0f, -0.3f, 0.0f};
        skelAsset.bones[1].mass = 15.0f;
        skelAsset.bones[1].hitboxTag = 20;

        skelAsset.bones[2].name = "Head";
        skelAsset.bones[2].parentIndex = 1;
        skelAsset.bones[2].shape = std::make_shared<cyphys::SphereShape>(0.18f);
        skelAsset.bones[2].bindWorldTransform.position = {0.0, 2.35, 0.0};
        skelAsset.bones[2].parentAnchor.position = {0.0f, 0.35f, 0.0f};
        skelAsset.bones[2].childAnchor.position = {0.0f, -0.2f, 0.0f};
        skelAsset.bones[2].mass = 5.0f;
        skelAsset.bones[2].hitboxTag = 99; // Headshot tag!

        cyphys::SkeletalPhysicsInstance skel(world, joints);
        CHECK(skel.instantiate(skelAsset, cyphys::WorldTransform::identity(), cyphys::SkeletalBodyMode::Kinematic));

        // Animate skeleton running at +6 m/s along X for 10 frames in Kinematic mode
        constexpr float dt = 1.0f / 60.0f;
        std::vector<cyphys::WorldTransform> animPose(3);
        for (int f = 1; f <= 10; ++f) {
            const double x = static_cast<double>(f) * 6.0 * static_cast<double>(dt);
            animPose[0] = {{x, 1.2, 0.0}, cyphys::Quat::identity()};
            animPose[1] = {{x, 1.8, 0.0}, cyphys::Quat::identity()};
            animPose[2] = {{x, 2.35, 0.0}, cyphys::Quat::identity()};
            skel.syncFromAnimationPose(animPose, dt);
            world.step(dt);
        }

        // Raycast at animated Head hitbox position (x = 1.0, y = 2.35) -> must identify Head bone & tag 99!
        cyphys::QueryFilter qHitbox{};
        qHitbox.complexity = cyphys::QueryComplexity::Simple;
        cyphys::RaycastHit headHit{};
        CHECK(world.queries().raycast({1.0, 2.35, -3.0}, {0.0f, 0.0f, 1.0f}, 6.0f, qHitbox, headHit));
        const int32_t hitBoneIdx = skel.findBoneByBody(headHit.bodyId);
        CHECK(hitBoneIdx == 2);
        CHECK(skel.boneHitboxTag(static_cast<size_t>(hitBoneIdx)) == 99);

        // Partial ragdoll: switch upper body (Chest + Head) to PhysicalAnimation while Pelvis stays Kinematic!
        skel.setBranchMode(1, cyphys::SkeletalBodyMode::PhysicalAnimation);
        CHECK(skel.boneMode(0) == cyphys::SkeletalBodyMode::Kinematic);
        CHECK(skel.boneMode(1) == cyphys::SkeletalBodyMode::PhysicalAnimation);
        CHECK(skel.boneMode(2) == cyphys::SkeletalBodyMode::PhysicalAnimation);

        // Switch full skeleton to Dynamic limp ragdoll -> must inherit ~6 m/s X momentum!
        skel.setMode(cyphys::SkeletalBodyMode::Dynamic);
        const float pelvisVxAtSwitch = world.getBodyLinearVelocity(skel.boneBody(0)).x;
        CHECK(pelvisVxAtSwitch > 5.0f && pelvisVxAtSwitch < 7.0f);

        for (int f = 0; f < 60; ++f) {
            world.step(dt);
        }
        CHECK(skel.isFinite());
        std::vector<cyphys::WorldTransform> readBack;
        skel.readBackBoneTransforms(readBack);
        CHECK(readBack.size() == 3);
        CHECK(readBack[0].position.x > 1.5); // carried forward by inherited running momentum!
    }

    if (gFailures == 0) {
        std::cout << "[PASS] SkeletalAndConvexRegression\n";
        return 0;
    }
    return 1;
}
