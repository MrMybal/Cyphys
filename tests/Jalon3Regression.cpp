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
    // 1. CCD High-Speed Projectile Test: 50,000 cm/s bullet vs 5 cm thin wall -> ZERO TUNNELING!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cfg.gravity = cyskalyr::Vec3::zero();
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc wallDesc;
        wallDesc.motionType = cyphys::MotionType::Static;
        wallDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{500.0f, 2.5f, 500.0f}); // 5 cm thick!
        wallDesc.transform.translation = {0.0, 500.0, 0.0};
        wallDesc.material.restitution = 0.5f;
        (void)world.createBody(wallDesc);

        cyphys::BodyDesc bulletDesc;
        bulletDesc.motionType = cyphys::MotionType::Dynamic;
        bulletDesc.shape = std::make_shared<cyphys::SphereShape>(5.0f);
        bulletDesc.transform.translation = {0.0, 0.0, 0.0};
        bulletDesc.linearVelocity = {0.0f, 50000.0f, 0.0f}; // moves 833 cm per frame (166x wall thickness!)
        bulletDesc.enableCcd = true;
        bulletDesc.material.restitution = 0.5f;
        auto bullet = world.createBody(bulletDesc);

        bool tunneled = false;
        for (int f = 0; f < 10; ++f) {
            world.step(1.0f / 60.0f);
            if (world.getBodyTransform(bullet).translation.y > 500.0) {
                tunneled = true;
            }
        }
        CHECK(!tunneled);
        CHECK(world.getBodyLinearVelocity(bullet).y < 0.0f); // bounced back!
    }

    // 2. Stable 20-link hanging chain (Point joints)
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cfg.solver.substeps = 4;
        cfg.solver.velocityIterations = 8;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        auto linkShape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{15.0f, 15.0f, 25.0f});
        cyphys::BodyDesc anchorDesc;
        anchorDesc.motionType = cyphys::MotionType::Static;
        anchorDesc.shape = linkShape;
        anchorDesc.transform.translation = {0.0, 0.0, 2000.0};
        cyphys::BodyId prev = world.createBody(anchorDesc);

        std::vector<cyphys::BodyId> links;
        for (int i = 1; i <= 20; ++i) {
            cyphys::BodyDesc bd;
            bd.motionType = cyphys::MotionType::Dynamic;
            bd.shape = linkShape;
            bd.transform.translation = {0.0, 0.0, 2000.0 - static_cast<double>(i) * 60.0};
            bd.massOverride = 1.0f;
            bd.allowSleep = false;
            auto cur = world.createBody(bd);
            links.push_back(cur);

            cyphys::JointDesc jd;
            jd.type = cyphys::JointType::Point;
            jd.bodyA = prev;
            jd.bodyB = cur;
            jd.localFrameA.translation = {0.0f, 0.0f, -30.0f};
            jd.localFrameB.translation = {0.0f, 0.0f, 30.0f};
            auto jid = joints.createJoint(jd);
            CHECK(jid.valid());
            prev = cur;
        }

        // Kick bottom link sideways to excite pendulum motion
        world.applyImpulse(links.back(), {0.0f, 400.0f, 0.0f});

        for (int f = 0; f < 180; ++f) {
            world.step(1.0f / 60.0f);
        }

        // Verify zero NaN and bounded chain length (~1200 cm below anchor at z=2000 -> z >= 700)
        const auto tailPos = world.getBodyTransform(links.back()).translation;
        CHECK(cyskalyr::isFinite(tailPos));
        CHECK(tailPos.z > 700.0 && tailPos.z < 1050.0);
    }

    // 3. Hinge motor + Breakable Fixed Joint + Slider + ConeTwist + 6-DOF
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        auto box = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});

        // 3a. Motorized Hinge spins body around Y
        cyphys::BodyDesc statDesc;
        statDesc.motionType = cyphys::MotionType::Static;
        statDesc.shape = box;
        statDesc.transform.translation = {0.0, 0.0, 500.0};
        auto hub = world.createBody(statDesc);

        cyphys::BodyDesc rotorDesc;
        rotorDesc.motionType = cyphys::MotionType::Dynamic;
        rotorDesc.shape = box;
        rotorDesc.transform.translation = {0.0, 0.0, 350.0};
        rotorDesc.gravityFactor = 0.0f;
        auto rotor = world.createBody(rotorDesc);

        cyphys::JointDesc hingeDesc;
        hingeDesc.type = cyphys::JointType::Hinge;
        hingeDesc.bodyA = hub;
        hingeDesc.bodyB = rotor;
        // Hinge axis (frame X) along the bodies' +Y.
        const cyskalyr::Quat hingeFrame{0.5f, 0.5f, 0.5f, 0.5f};
        hingeDesc.localFrameA = {{0.0f, 0.0f, 0.0f}, hingeFrame};
        hingeDesc.localFrameB = {{0.0f, 0.0f, 150.0f}, hingeFrame};
        hingeDesc.enableMotor = true;
        hingeDesc.motorTargetVelocity = 4.0f;
        hingeDesc.maxMotorForceOrTorque = 5.0e6f;
        (void)joints.createJoint(hingeDesc);

        // 3b. Breakable Fixed Joint snaps under heavy load
        cyphys::BodyDesc ceilDesc = statDesc;
        ceilDesc.transform.translation = {0.0, 1000.0, 500.0};
        auto ceilBody = world.createBody(ceilDesc);

        cyphys::BodyDesc weightDesc;
        weightDesc.motionType = cyphys::MotionType::Dynamic;
        weightDesc.shape = box;
        weightDesc.transform.translation = {0.0, 1000.0, 400.0};
        weightDesc.massOverride = 50.0f; // weight = 49050 kg.cm/s^2 (490.5 N)!
        auto heavyWeight = world.createBody(weightDesc);

        cyphys::JointDesc breakableDesc;
        breakableDesc.type = cyphys::JointType::Fixed;
        breakableDesc.bodyA = ceilBody;
        breakableDesc.bodyB = heavyWeight;
        breakableDesc.localFrameA.translation = {0.0f, 0.0f, -50.0f};
        breakableDesc.localFrameB.translation = {0.0f, 0.0f, 50.0f};
        breakableDesc.breakForce = 10000.0f; // 49050 >> 10000 kg.cm/s^2 -> must snap!
        auto breakableId = joints.createJoint(breakableDesc);

        for (int f = 0; f < 60; ++f) {
            world.step(1.0f / 60.0f);
        }

        CHECK(world.getBodyAngularVelocity(rotor).y > 2.5f);
        CHECK(joints.isBroken(breakableId));
        CHECK(world.getBodyTransform(heavyWeight).translation.z < 200.0);
    }

    // 4. LocalPhysicsGrid moving at 20 km/s (2e6 cm/s) at 10^8 km (= 10^13 cm) from origin!
    {
        cyphys::LocalGridConfig gridCfg;
        gridCfg.initialTransform.translation = {2.0e13, 1.0e13, -5.0e12}; // 10^8 km!
        gridCfg.initialLinearVelocity = {0.0f, 2.0e6f, 0.0f};          // 20 km/s!
        gridCfg.localGravity = {0.0f, 0.0f, -981.0f};
        gridCfg.worldConfig.workerThreads = 1;
        cyphys::LocalPhysicsGrid ship(gridCfg);

        // Deck floor inside ship
        cyphys::BodyDesc deckDesc;
        deckDesc.motionType = cyphys::MotionType::Static;
        deckDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{2000.0f, 2000.0f, 50.0f});
        deckDesc.transform.translation = {0.0, 0.0, -50.0};
        (void)ship.localWorld().createBody(deckDesc);

        // Stack of 5 crates on deck inside ship
        auto crateShape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
        std::vector<cyphys::BodyId> crates;
        for (int i = 0; i < 5; ++i) {
            cyphys::BodyDesc cd;
            cd.motionType = cyphys::MotionType::Dynamic;
            cd.shape = crateShape;
            cd.transform.translation = {0.0, 0.0, 50.0 + static_cast<double>(i) * 100.0};
            crates.push_back(ship.localWorld().createBody(cd));
        }

        // Simulate 2 seconds (ship travels 40 km = 4e6 cm in deep space!)
        for (int f = 0; f < 120; ++f) {
            ship.step(1.0f / 60.0f);
        }

        const auto topLocal = ship.localWorld().getBodyTransform(crates.back()).translation;
        CHECK(std::fabs(topLocal.y) < 5.0);
        CHECK(std::fabs(topLocal.z - 450.0) < 15.0);
        CHECK(std::fabs(ship.gridTransform().translation.y - (1.0e13 + 4.0e6)) < 100.0);

        // Seamless airlock transition: eject top crate into global space world!
        cyphys::PhysicsWorldConfig spaceCfg;
        spaceCfg.gravity = cyskalyr::Vec3::zero();
        spaceCfg.workerThreads = 1;
        cyphys::PhysicsWorld spaceWorld(spaceCfg);

        auto ejectedId = ship.transferBodyToWorld(crates.back(), spaceWorld);
        CHECK(ejectedId.valid());
        CHECK(!ship.localWorld().isBodyValid(crates.back()));
        const auto ejectedVel = spaceWorld.getBodyLinearVelocity(ejectedId);
        // Ejected crate inherits ship's 2e6 cm/s velocity seamlessly!
        CHECK(cyskalyr::abs(ejectedVel.y - 2.0e6f) < 100.0f);

        // Re-entry back into ship hangar preserves local position & near-zero relative velocity
        auto reenteredId = ship.transferBodyFromWorld(ejectedId, spaceWorld);
        CHECK(reenteredId.valid());
        CHECK(cyskalyr::length(ship.localWorld().getBodyLinearVelocity(reenteredId)) < 100.0f);
    }

    if (gFailures == 0) {
        std::cout << "[PASS] Jalon3Regression\n";
        return 0;
    }
    return 1;
}
