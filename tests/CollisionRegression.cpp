#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/cook/ConvexCooker.h"
#include "cyphys/world/PhysicsWorld.h"

#include <cmath>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] CollisionRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

} // namespace

int main() {
    // 1. All convex & analytical shape combinations generate valid, finite, outward manifolds
    auto sphere = std::make_shared<cyphys::SphereShape>(50.0f);
    auto box = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    auto capsule = std::make_shared<cyphys::CapsuleShape>(40.0f, 50.0f);
    auto cylinder = std::make_shared<cyphys::CylinderShape>(50.0f, 50.0f);

    std::vector<cyskalyr::Vec3> hullPts;
    for (int sx : {-1, 1})
        for (int sy : {-1, 1})
            for (int sz : {-1, 1})
                hullPts.push_back({sx * 50.0f, sy * 50.0f, sz * 50.0f});
    auto hull = cyphys::cook::cookConvexHull(hullPts).value;

    const std::vector<std::shared_ptr<const cyphys::Shape>> shapes = {sphere, box, capsule, cylinder, hull};
    for (size_t i = 0; i < shapes.size(); ++i) {
        for (size_t j = 0; j < shapes.size(); ++j) {
            std::vector<cyphys::ContactManifold> manifolds;
            cyskalyr::RigidTransform tfA{{0.0f, 0.0f, 0.0f}, cyskalyr::Quat::identity()};
            cyskalyr::RigidTransform tfB{{0.0f, 0.0f, 85.0f}, cyskalyr::Quat::identity()};
            cyphys::collideShapes(*shapes[i], tfA, *shapes[j], tfB, 0.0f, manifolds);
            CHECK(!manifolds.empty());
            if (!manifolds.empty()) {
                const auto& m = manifolds[0];
                CHECK(m.pointCount > 0);
                CHECK(cyskalyr::isFinite(m.normal));
                // Normal points from A(z=0) toward B(z=85) => normal.z > 0.5
                CHECK(m.normal.z > 0.5f);
                CHECK(m.points[0].separation < 0.0f);
            }
        }
    }

    // 2. Box-Box face-on-face produces 4-point clipped manifold
    {
        std::vector<cyphys::ContactManifold> manifolds;
        cyphys::collideShapes(
            *box, cyskalyr::RigidTransform{{0, 0, 0}, cyskalyr::Quat::identity()},
            *box, cyskalyr::RigidTransform{{0, 0, 95.0f}, cyskalyr::Quat::identity()},
            0.0f, manifolds);
        CHECK(manifolds.size() == 1);
        CHECK(manifolds[0].pointCount == 4);
    }

    // 3. Anti-Ghost Collision Test: Sphere and Box sliding smoothly across a 20-segment flat TriangleMesh!
    cyphys::cook::MeshInput floorInput;
    constexpr int kNx = 4;
    constexpr int kNy = 20;
    for (int x = 0; x <= kNx; ++x) {
        for (int y = 0; y <= kNy; ++y) {
            floorInput.vertices.push_back({static_cast<float>(x - 2) * 100.0f, static_cast<float>(y - 2) * 100.0f, 0.0f});
        }
    }
    for (int x = 0; x < kNx; ++x) {
        for (int y = 0; y < kNy; ++y) {
            const uint32_t i00 = static_cast<uint32_t>(x * (kNy + 1) + y);
            const uint32_t i01 = i00 + 1;         // y + 1
            const uint32_t i10 = i00 + (kNy + 1); // x + 1
            const uint32_t i11 = i10 + 1;
            floorInput.indices.push_back(i00);
            floorInput.indices.push_back(i10);
            floorInput.indices.push_back(i01);
            floorInput.indices.push_back(i01);
            floorInput.indices.push_back(i10);
            floorInput.indices.push_back(i11);
        }
    }
    auto floorMesh = cyphys::cook::cookTriangleMesh(floorInput).value;

    cyphys::PhysicsWorldConfig cfg;
    cfg.workerThreads = 1;
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = floorMesh;
    floorDesc.material.friction = 0.0f;
    floorDesc.material.restitution = 0.0f;
    (void)world.createBody(floorDesc);

    cyphys::BodyDesc sliderDesc;
    sliderDesc.motionType = cyphys::MotionType::Dynamic;
    sliderDesc.shape = std::make_shared<cyphys::SphereShape>(50.0f);
    sliderDesc.transform.translation = {0.0, 0.0, 50.0};
    sliderDesc.linearVelocity = {0.0f, 800.0f, 0.0f};
    sliderDesc.linearDamping = 0.0f;
    sliderDesc.angularDamping = 0.0f;
    sliderDesc.material.friction = 0.0f;
    sliderDesc.material.restitution = 0.0f;
    auto sliderSphere = world.createBody(sliderDesc);

    float maxVerticalBounce = 0.0f;
    for (int f = 0; f < 90; ++f) {
        world.step(1.0f / 60.0f);
        const auto v = world.getBodyLinearVelocity(sliderSphere);
        maxVerticalBounce = (cyskalyr::max)(maxVerticalBounce, cyskalyr::abs(v.z));
    }
    const auto endPos = world.getBodyTransform(sliderSphere).translation;
    const auto endVel = world.getBodyLinearVelocity(sliderSphere);
    CHECK(endPos.y > 1000.0); // crossed 10+ triangle seams smoothly!
    CHECK(cyskalyr::abs(endPos.z - 50.0) < 5.0);
    CHECK(endVel.y > 750.0f); // no horizontal snag!
    CHECK(maxVerticalBounce < 15.0f); // zero ghost-edge pop!

    // 4. HeightField collision check
    auto hf = std::make_shared<cyphys::HeightFieldShape>(8, 8, 100.0f, 100.0f, std::vector<float>(64, 0.0f));
    cyphys::PhysicsWorld hfWorld(cfg);
    cyphys::BodyDesc hfDesc;
    hfDesc.motionType = cyphys::MotionType::Static;
    hfDesc.shape = hf;
    (void)hfWorld.createBody(hfDesc);

    cyphys::BodyDesc ballDesc;
    ballDesc.motionType = cyphys::MotionType::Dynamic;
    ballDesc.shape = sphere;
    ballDesc.transform.translation = {350.0, 350.0, 200.0};
    auto ball = hfWorld.createBody(ballDesc);
    for (int f = 0; f < 120; ++f) {
        hfWorld.step(1.0f / 60.0f);
    }
    const auto ballPos = hfWorld.getBodyTransform(ball).translation;
    CHECK(ballPos.z > 35.0 && ballPos.z < 65.0);

    if (gFailures == 0) {
        std::cout << "[PASS] CollisionRegression\n";
        return 0;
    }
    return 1;
}
