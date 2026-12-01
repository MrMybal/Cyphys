#include "cyphys/Cyphys.h"

#include <cmath>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] SoftBodyDeformableRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

} // namespace

int main() {
    // 1. 3D Volumetric Tetrahedral Soft Cube (jelly/rubber): drops onto floor, squishes, preserves volume & rebounds!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{2000.0f, 2000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        (void)world.createBody(floorDesc);

        cyphys::XpbdSettings s{};
        s.substeps = 8;
        s.constraintIterations = 4;
        s.particleRadius = 4.0f;
        cyphys::XpbdSoftBody jelly({0.0, 0.0, 0.0}, s);
        jelly.buildTetrahedralBox({0.0f, 0.0f, 150.0f}, {100.0f, 100.0f, 100.0f}, 2, 2, 2, 4.0f, 0.0005f, 1.0e4f);

        const float restVol = jelly.restTotalVolume();
        CHECK(cyskalyr::abs(restVol - 1.0e6f) < 1.0e3f);
        CHECK(!jelly.surfaceIndices().empty());

        // Build a TriangleMeshShape representing the soft body's outer shell for real-time BVH refit!
        cyphys::cook::MeshInput surfIn;
        surfIn.vertices.resize(jelly.particles().size());
        for (size_t i = 0; i < jelly.particles().size(); ++i) {
            surfIn.vertices[i] = jelly.particles()[i].position;
        }
        surfIn.indices = jelly.surfaceIndices();
        auto softMesh = cyphys::cook::cookTriangleMesh(surfIn).value;

        for (int f = 0; f < 120; ++f) {
            jelly.step(world, 1.0f / 60.0f);
            world.step(1.0f / 60.0f);
        }

        CHECK(jelly.allFinite());
        const float settledVol = jelly.currentTotalVolume();
        // Volume must be conserved within 10% (no flat pancake collapse or inversion!)
        CHECK(settledVol > restVol * 0.90f && settledVol < restVol * 1.10f);

        // Verify soft cube is resting cleanly on the floor (Z ~ 0..110 cm) and surface BVH refits accurately!
        CHECK(jelly.refitSurfaceMesh(*softMesh));
        cyphys::LocalRayHit softHit{};
        CHECK(softMesh->raycastLocal({0.0f, 0.0f, 500.0f}, {0.0f, 0.0f, -1.0f}, 1000.0f, softHit));
        CHECK(softHit.t > 350.0f && softHit.t < 450.0f); // top of ~100 cm soft cube resting on Z=0 floor!
    }

    // 2. Plastic Deformation (denting / crumpled metal): high-velocity impact permanently dents soft box!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cfg.gravity = cyskalyr::Vec3::zero();
        cyphys::PhysicsWorld world(cfg);

        // Static wall behind the metal box
        cyphys::BodyDesc wallDesc;
        wallDesc.motionType = cyphys::MotionType::Static;
        wallDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{500.0f, 50.0f, 500.0f});
        wallDesc.transform.translation = {0.0, 150.0, 0.0};
        (void)world.createBody(wallDesc);

        // Heavy fast ram hitting from -Y
        cyphys::BodyDesc ramDesc;
        ramDesc.motionType = cyphys::MotionType::Kinematic;
        ramDesc.shape = std::make_shared<cyphys::SphereShape>(45.0f);
        ramDesc.transform.translation = {0.0, -120.0, 0.0};
        ramDesc.linearVelocity = {0.0f, 600.0f, 0.0f};
        auto ram = world.createBody(ramDesc);

        cyphys::XpbdSettings plasticSet{};
        plasticSet.substeps = 8;
        plasticSet.constraintIterations = 4;
        plasticSet.plasticYieldStrain = 0.04f; // >4% strain yields plastically!
        plasticSet.plasticCreepRate = 0.7f;
        plasticSet.maxPlasticStrain = 0.45f;
        cyphys::XpbdSoftBody metal({0.0, 0.0, 0.0}, plasticSet);
        metal.buildTetrahedralBox({0.0f, 20.0f, 0.0f}, {100.0f, 120.0f, 100.0f}, 2, 2, 2, 5.0f, 0.0002f, 1.0e6f);

        CHECK(metal.averagePlasticStrain() == 0.0f);

        // Ram crushes into the box for 18 frames, then backs off
        for (int f = 0; f < 40; ++f) {
            if (f == 18) world.setBodyLinearVelocity(ram, {0.0f, -400.0f, 0.0f});
            world.step(1.0f / 60.0f);
            metal.step(world, 1.0f / 60.0f);
        }

        CHECK(metal.allFinite());
        CHECK(metal.averagePlasticStrain() > 0.02f); // Permanent plastic denting recorded!
    }

    // 3. Particle attachment to moving kinematic body (cape/rope attached to moving character/bone) + Capsule collision!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);

        // Moving kinematic capsule (e.g. skeletal bone / character torso)
        cyphys::BodyDesc moverDesc;
        moverDesc.motionType = cyphys::MotionType::Kinematic;
        moverDesc.shape = std::make_shared<cyphys::CapsuleShape>(30.0f, 50.0f);
        moverDesc.transform.translation = {0.0, 0.0, 200.0};
        moverDesc.linearVelocity = {0.0f, 300.0f, 0.0f};
        auto mover = world.createBody(moverDesc);

        cyphys::XpbdSoftBody rope({0.0, 0.0, 200.0});
        rope.buildRope({0.0f, 0.0f, 50.0f}, {0.0f, 0.0f, -100.0f}, 8, 0.1f, 0.0001f, false);
        rope.attachParticleToBody(0, mover, {0.0f, 0.0f, 50.0f}, 0.0f); // hard pin to top of moving capsule!

        for (int f = 0; f < 60; ++f) {
            world.step(1.0f / 60.0f);
            rope.step(world, 1.0f / 60.0f);
        }

        CHECK(rope.allFinite());
        const auto anchorWorld = cyskalyr::transformPoint(world.getBodyTransform(mover), cyskalyr::Vec3{0.0f, 0.0f, 50.0f});
        const auto pinnedPos = rope.particleWorldPosition(0);
        // Pinned particle tracks the moving capsule exactly (~300 cm traveled!)
        CHECK(cyskalyr::length(pinnedPos - anchorWorld) < 5.0);
        CHECK(rope.particleWorldPosition(8).y > 150.0); // Tail trailed behind!
    }

    if (gFailures == 0) {
        std::cout << "[PASS] SoftBodyDeformableRegression (3D Tetrahedral Volume + Plastic Denting + Body Attachment + Surface Refit)\n";
        return 0;
    }
    return 1;
}
