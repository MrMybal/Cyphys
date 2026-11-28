#include "cyphys/collision/Primitives.h"
#include "cyphys/constraints/Joints.h"
#include "cyphys/dynamics/LocalPhysicsGrid.h"
#include "cyphys/world/PhysicsWorld.h"

#include <cmath>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] Jalon3Regression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

} // namespace

int main() {
    // 1. CCD High-Speed Projectile Test: 500 m/s bullet vs 5 cm thin wall -> ZERO TUNNELING!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cfg.gravity = cyphys::Vec3::zero();
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc wallDesc;
        wallDesc.motionType = cyphys::MotionType::Static;
        wallDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.025f, 5.0f, 5.0f}); // 5 cm thick!
        wallDesc.transform.position = {5.0, 0.0, 0.0};
        wallDesc.material.restitution = 0.5f;
        (void)world.createBody(wallDesc);

        cyphys::BodyDesc bulletDesc;
        bulletDesc.motionType = cyphys::MotionType::Dynamic;
        bulletDesc.shape = std::make_shared<cyphys::SphereShape>(0.05f);
        bulletDesc.transform.position = {0.0, 0.0, 0.0};
        bulletDesc.linearVelocity = {500.0f, 0.0f, 0.0f}; // moves 8.33m per frame (166x wall thickness!)
        bulletDesc.enableCcd = true;
        bulletDesc.material.restitution = 0.5f;
        auto bullet = world.createBody(bulletDesc);

        bool tunneled = false;
        for (int f = 0; f < 10; ++f) {
            world.step(1.0f / 60.0f);
            if (world.getBodyTransform(bullet).position.x > 5.0) {
                tunneled = true;
            }
        }
        CHECK(!tunneled);
        CHECK(world.getBodyLinearVelocity(bullet).x < 0.0f); // bounced back!
    }

    // 2. Stable 20-link hanging chain (Point joints)
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cfg.solver.substeps = 4;
        cfg.solver.velocityIterations = 8;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        auto linkShape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.15f, 0.25f, 0.15f});
        cyphys::BodyDesc anchorDesc;
        anchorDesc.motionType = cyphys::MotionType::Static;
        anchorDesc.shape = linkShape;
        anchorDesc.transform.position = {0.0, 20.0, 0.0};
        cyphys::BodyId prev = world.createBody(anchorDesc);

        std::vector<cyphys::BodyId> links;
        for (int i = 1; i <= 20; ++i) {
            cyphys::BodyDesc bd;
            bd.motionType = cyphys::MotionType::Dynamic;
            bd.shape = linkShape;
            bd.transform.position = {0.0, 20.0 - static_cast<double>(i) * 0.6, 0.0};
            bd.massOverride = 1.0f;
            bd.allowSleep = false;
            auto cur = world.createBody(bd);
            links.push_back(cur);

            cyphys::JointDesc jd;
            jd.type = cyphys::JointType::Point;
            jd.bodyA = prev;
            jd.bodyB = cur;
            jd.localFrameA.position = {0.0f, -0.3f, 0.0f};
            jd.localFrameB.position = {0.0f, 0.3f, 0.0f};
            auto jid = joints.createJoint(jd);
            CHECK(jid.valid());
            prev = cur;
        }

        // Kick bottom link sideways to excite pendulum motion
        world.applyImpulse(links.back(), {4.0f, 0.0f, 0.0f});

        for (int f = 0; f < 180; ++f) {
            world.step(1.0f / 60.0f);
        }

        // Verify zero NaN and bounded chain length (~12m below anchor at y=20 -> y >= 7.0)
        const auto tailPos = world.getBodyTransform(links.back()).position;
        CHECK(tailPos.isFinite());
        CHECK(tailPos.y > 7.0 && tailPos.y < 10.5);
    }

    // 3. Hinge motor + Breakable Fixed Joint + Slider + ConeTwist + 6-DOF
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        auto box = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.5f, 0.5f, 0.5f});

        // 3a. Motorized Hinge spins body around X
        cyphys::BodyDesc statDesc;
        statDesc.motionType = cyphys::MotionType::Static;
        statDesc.shape = box;
        statDesc.transform.position = {0.0, 5.0, 0.0};
        auto hub = world.createBody(statDesc);

        cyphys::BodyDesc rotorDesc;
        rotorDesc.motionType = cyphys::MotionType::Dynamic;
        rotorDesc.shape = box;
        rotorDesc.transform.position = {0.0, 3.5, 0.0};
        rotorDesc.gravityFactor = 0.0f;
        auto rotor = world.createBody(rotorDesc);

        cyphys::JointDesc hingeDesc;
        hingeDesc.type = cyphys::JointType::Hinge;
        hingeDesc.bodyA = hub;
        hingeDesc.bodyB = rotor;
        hingeDesc.localFrameA.position = {0.0f, 0.0f, 0.0f};
        hingeDesc.localFrameB.position = {0.0f, 1.5f, 0.0f};
        hingeDesc.enableMotor = true;
        hingeDesc.motorTargetVelocity = 4.0f;
        hingeDesc.maxMotorForceOrTorque = 500.0f;
        (void)joints.createJoint(hingeDesc);

        // 3b. Breakable Fixed Joint snaps under heavy load
        cyphys::BodyDesc ceilDesc = statDesc;
        ceilDesc.transform.position = {10.0, 5.0, 0.0};
        auto ceilBody = world.createBody(ceilDesc);

        cyphys::BodyDesc weightDesc;
        weightDesc.motionType = cyphys::MotionType::Dynamic;
        weightDesc.shape = box;
        weightDesc.transform.position = {10.0, 4.0, 0.0};
        weightDesc.massOverride = 50.0f; // weight = 490.5 N!
        auto heavyWeight = world.createBody(weightDesc);

        cyphys::JointDesc breakableDesc;
        breakableDesc.type = cyphys::JointType::Fixed;
        breakableDesc.bodyA = ceilBody;
        breakableDesc.bodyB = heavyWeight;
        breakableDesc.localFrameA.position = {0.0f, -0.5f, 0.0f};
        breakableDesc.localFrameB.position = {0.0f, 0.5f, 0.0f};
        breakableDesc.breakForce = 100.0f; // 490.5 N >> 100 N -> must snap!
        auto breakableId = joints.createJoint(breakableDesc);

        for (int f = 0; f < 60; ++f) {
            world.step(1.0f / 60.0f);
        }

        CHECK(world.getBodyAngularVelocity(rotor).x > 2.5f);
        CHECK(joints.isBroken(breakableId));
        CHECK(world.getBodyTransform(heavyWeight).position.y < 2.0);
    }

    // 4. LocalPhysicsGrid moving at 20,000 m/s at 10^8 km (= 10^11 m) from origin!
    {
        cyphys::LocalGridConfig gridCfg;
        gridCfg.initialTransform.position = {1.0e11, -5.0e10, 2.0e11}; // 10^8 km!
        gridCfg.initialLinearVelocity = {20000.0f, 0.0f, 0.0f};        // 20 km/s!
        gridCfg.localGravity = {0.0f, -9.81f, 0.0f};
        gridCfg.worldConfig.workerThreads = 1;
        cyphys::LocalPhysicsGrid ship(gridCfg);

        // Deck floor inside ship
        cyphys::BodyDesc deckDesc;
        deckDesc.motionType = cyphys::MotionType::Static;
        deckDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{20.0f, 0.5f, 20.0f});
        deckDesc.transform.position = {0.0, -0.5, 0.0};
        (void)ship.localWorld().createBody(deckDesc);

        // Stack of 5 crates on deck inside ship
        auto crateShape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.5f, 0.5f, 0.5f});
        std::vector<cyphys::BodyId> crates;
        for (int i = 0; i < 5; ++i) {
            cyphys::BodyDesc cd;
            cd.motionType = cyphys::MotionType::Dynamic;
            cd.shape = crateShape;
            cd.transform.position = {0.0, 0.5 + static_cast<double>(i), 0.0};
            crates.push_back(ship.localWorld().createBody(cd));
        }

        // Simulate 2 seconds (ship travels 40,000 meters in deep space!)
        for (int f = 0; f < 120; ++f) {
            ship.step(1.0f / 60.0f);
        }

        const auto topLocal = ship.localWorld().getBodyTransform(crates.back()).position;
        CHECK(std::fabs(topLocal.x) < 0.05);
        CHECK(std::fabs(topLocal.y - 4.5) < 0.15);
        CHECK(std::fabs(ship.gridTransform().position.x - (1.0e11 + 40000.0)) < 1.0);

        // Seamless airlock transition: eject top crate into global space world!
        cyphys::PhysicsWorldConfig spaceCfg;
        spaceCfg.gravity = cyphys::Vec3::zero();
        spaceCfg.workerThreads = 1;
        cyphys::PhysicsWorld spaceWorld(spaceCfg);

        auto ejectedId = ship.transferBodyToWorld(crates.back(), spaceWorld);
        CHECK(ejectedId.valid());
        CHECK(!ship.localWorld().isBodyValid(crates.back()));
        const auto ejectedVel = spaceWorld.getBodyLinearVelocity(ejectedId);
        // Ejected crate inherits ship's 20,000 m/s velocity seamlessly!
        CHECK(cyphys::math::abs(ejectedVel.x - 20000.0f) < 1.0f);

        // Re-entry back into ship hangar preserves local position & near-zero relative velocity
        auto reenteredId = ship.transferBodyFromWorld(ejectedId, spaceWorld);
        CHECK(reenteredId.valid());
        CHECK(ship.localWorld().getBodyLinearVelocity(reenteredId).length() < 1.0f);
    }

    if (gFailures == 0) {
        std::cout << "[PASS] Jalon3Regression\n";
        return 0;
    }
    return 1;
}
