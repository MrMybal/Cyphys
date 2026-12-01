#include "cyphys/Cyphys.h"

#include <cmath>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] SystemsRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

} // namespace

int main() {
    // 1. CharacterController: walking, stair step-up, moving platform carry, and dynamic box pushing
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);

        // Ground floor (top at Y = 0)
        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{40.0f, 1.0f, 40.0f});
        floorDesc.transform.position = {0.0, -1.0, 0.0};
        (void)world.createBody(floorDesc);

        // A 0.25m high step at X = 2.0..4.0
        cyphys::BodyDesc stepDesc;
        stepDesc.motionType = cyphys::MotionType::Static;
        stepDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{1.0f, 0.125f, 3.0f});
        stepDesc.transform.position = {3.0, 0.125, 0.0};
        (void)world.createBody(stepDesc);

        // A dynamic crate at X = 4.5 to be pushed
        cyphys::BodyDesc crateDesc;
        crateDesc.motionType = cyphys::MotionType::Dynamic;
        crateDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.4f, 0.4f, 0.4f});
        crateDesc.transform.position = {4.8, 0.4, 0.0};
        crateDesc.massOverride = 5.0f;
        auto crate = world.createBody(crateDesc);

        cyphys::CharacterSettings cSet;
        cSet.radius = 0.35f;
        cSet.halfHeight = 0.55f; // total bottom is 0.90 below center
        cSet.stepUpHeight = 0.35f;
        cyphys::CharacterController character(world, {0.0, 0.95, 0.0}, cSet);

        // Walk forward +X across floor, climb step at X=2..4, and push crate!
        for (int f = 0; f < 140; ++f) {
            character.update({3.0f, 0.0f, 0.0f}, 1.0f / 60.0f);
            world.step(1.0f / 60.0f);
        }

        CHECK(character.position().isFinite());
        CHECK(character.position().x > 3.5);
        CHECK(world.getBodyTransform(crate).position.x > 5.0); // pushed dynamic crate!
        // Standing on the crate must not push it: the push fed back into the carry and the crate ran away
        // (above 9 m/s at frame 140). One push from the side, then friction slows it down.
        CHECK(world.getBodyLinearVelocity(crate).length() < 5.0f);

        // The character may be stepping off the crate at frame 140: once it stops, it must stand.
        for (int f = 0; f < 60 && !character.isGrounded(); ++f) {
            character.update({0.0f, 0.0f, 0.0f}, 1.0f / 60.0f);
            world.step(1.0f / 60.0f);
        }
        CHECK(character.isGrounded());

        // Moving kinematic platform test
        cyphys::PhysicsWorld platWorld(cfg);
        cyphys::BodyDesc platDesc;
        platDesc.motionType = cyphys::MotionType::Kinematic;
        platDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{3.0f, 0.25f, 3.0f});
        platDesc.transform.position = {0.0, -0.25, 0.0};
        platDesc.linearVelocity = {4.0f, 0.0f, 0.0f};
        (void)platWorld.createBody(platDesc);

        cyphys::CharacterController rider(platWorld, {0.0, 0.92, 0.0}, cSet);
        for (int f = 0; f < 60; ++f) {
            rider.update({0.0f, 0.0f, 0.0f}, 1.0f / 60.0f);
            platWorld.step(1.0f / 60.0f);
        }
        // Rider stood still locally but was carried ~4 meters by moving platform!
        CHECK(rider.position().x > 3.5 && rider.position().x < 4.5);
    }

    // 2. Ragdoll: articulated 5-bone skeleton with ConeTwist motor pose drive & limp fall (zero NaN)
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{20.0f, 1.0f, 20.0f});
        floorDesc.transform.position = {0.0, -1.0, 0.0};
        (void)world.createBody(floorDesc);

        auto torsoShape = std::make_shared<cyphys::CapsuleShape>(0.2f, 0.3f);
        auto limbShape = std::make_shared<cyphys::CapsuleShape>(0.1f, 0.25f);

        std::vector<cyphys::RagdollBoneDesc> bones(5);
        // 0: pelvis/root
        bones[0].name = "Pelvis";
        bones[0].parentIndex = -1;
        bones[0].shape = torsoShape;
        bones[0].initialTransform.position = {0.0, 2.0, 0.0};
        bones[0].mass = 15.0f;

        // 1: chest
        bones[1].name = "Chest";
        bones[1].parentIndex = 0;
        bones[1].shape = torsoShape;
        bones[1].initialTransform.position = {0.0, 2.7, 0.0};
        bones[1].parentAnchor.position = {0.0f, 0.35f, 0.0f};
        bones[1].childAnchor.position = {0.0f, -0.35f, 0.0f};
        bones[1].mass = 12.0f;

        // 2: head
        bones[2].name = "Head";
        bones[2].parentIndex = 1;
        bones[2].shape = std::make_shared<cyphys::SphereShape>(0.15f);
        bones[2].initialTransform.position = {0.0, 3.25, 0.0};
        bones[2].parentAnchor.position = {0.0f, 0.35f, 0.0f};
        bones[2].childAnchor.position = {0.0f, -0.2f, 0.0f};
        bones[2].mass = 4.0f;

        // 3 & 4: left/right legs
        bones[3].name = "LeftLeg";
        bones[3].parentIndex = 0;
        bones[3].shape = limbShape;
        bones[3].initialTransform.position = {-0.2, 1.3, 0.0};
        bones[3].parentAnchor.position = {-0.2f, -0.35f, 0.0f};
        bones[3].childAnchor.position = {0.0f, 0.35f, 0.0f};
        bones[3].mass = 7.0f;

        bones[4] = bones[3];
        bones[4].name = "RightLeg";
        bones[4].initialTransform.position = {0.2, 1.3, 0.0};
        bones[4].parentAnchor.position = {0.2f, -0.35f, 0.0f};

        cyphys::Ragdoll ragdoll(world, joints);
        CHECK(ragdoll.build(bones));
        ragdoll.driveToPose({
            cyphys::Quat::identity(),
            cyphys::Quat::fromAxisAngle(cyphys::Vec3::unitZ(), 0.1f),
            cyphys::Quat::identity(),
            cyphys::Quat::identity(),
            cyphys::Quat::identity(),
        });

        for (int f = 0; f < 90; ++f) {
            if (f == 45) ragdoll.setMotorsEnabled(false);
            world.step(1.0f / 60.0f);
        }
        CHECK(ragdoll.isFinite());
        CHECK(ragdoll.boneTransform(0).position.y > -0.2 && ragdoll.boneTransform(0).position.y < 3.0);
    }

    // 3. VehicleController: 4-wheel suspension support, acceleration, steering, anti-roll, transmission
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc roadDesc;
        roadDesc.motionType = cyphys::MotionType::Static;
        roadDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{200.0f, 1.0f, 200.0f});
        roadDesc.transform.position = {0.0, -1.0, 0.0};
        (void)world.createBody(roadDesc);

        cyphys::BodyDesc chassisDesc;
        chassisDesc.motionType = cyphys::MotionType::Dynamic;
        chassisDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.9f, 0.35f, 2.0f});
        chassisDesc.transform.position = {0.0, 0.9, 0.0};
        chassisDesc.massOverride = 1200.0f;
        chassisDesc.allowSleep = false;
        auto chassis = world.createBody(chassisDesc);

        cyphys::VehicleDesc vDesc;
        vDesc.chassisBody = chassis;
        const cyphys::Vec3 attach[4] = {
            {-0.85f, -0.2f,  1.3f}, // FL (0)
            { 0.85f, -0.2f,  1.3f}, // FR (1)
            {-0.85f, -0.2f, -1.3f}, // RL (2)
            { 0.85f, -0.2f, -1.3f}, // RR (3)
        };
        const int pairs[4] = {1, 0, 3, 2};
        for (int i = 0; i < 4; ++i) {
            cyphys::WheelDesc w{};
            w.chassisAttachment = attach[i];
            w.isSteerable = (i < 2);
            w.isDriven = true;
            w.antiRollPairIndex = pairs[i];
            vDesc.wheels.push_back(w);
        }

        cyphys::VehicleController vehicle(world, vDesc);
        cyphys::VehicleInput inp{};
        inp.throttle = 0.85f;
        inp.steerAngle = 0.08f;

        for (int f = 0; f < 180; ++f) {
            vehicle.update(inp, 1.0f / 60.0f);
            world.step(1.0f / 60.0f);
        }

        const auto pos = world.getBodyTransform(chassis).position;
        CHECK(pos.isFinite());
        CHECK(pos.y > 0.4 && pos.y < 1.3); // suspension holds chassis cleanly off ground!
        CHECK(vehicle.forwardSpeed() > 5.0f); // accelerated smoothly!
        CHECK(std::fabs(pos.x) > 0.5); // steered!
        CHECK(vehicle.engineRpm() > 900.0f);
    }

    // 4. XPBD SoftBody (Cloth draped over a dynamic/static sphere + bidirectional coupling)
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc sphereDesc;
        sphereDesc.motionType = cyphys::MotionType::Static;
        sphereDesc.shape = std::make_shared<cyphys::SphereShape>(0.6f);
        sphereDesc.transform.position = {1.0, -0.7, 1.0};
        (void)world.createBody(sphereDesc);

        cyphys::XpbdSoftBody cloth({0.0, 0.2, 0.0});
        cloth.buildClothGrid(8, 8, 0.3f, 0.1f, 0.0001f, 0.005f, true);

        for (int f = 0; f < 120; ++f) {
            cloth.step(world, 1.0f / 60.0f);
            world.step(1.0f / 60.0f);
        }

        CHECK(cloth.allFinite());
        // Top row remained pinned at Y=0.2; bottom row draped down under gravity!
        CHECK(std::fabs(cloth.particleWorldPosition(0).y - 0.2) < 1e-4);
        CHECK(cloth.particleWorldPosition(63).y < -0.5);
    }

    // 5. Destruction: FractureCluster splits into multiple fragments on explosion!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{30.0f, 1.0f, 30.0f});
        floorDesc.transform.position = {0.0, -1.0, 0.0};
        (void)world.createBody(floorDesc);

        cyphys::FractureCluster wall(world, joints);
        wall.buildBoxGrid({0.0, 0.5, 0.0}, 3, 3, 1, {0.45f, 0.45f, 0.45f}, 2.0f, 250.0f, 250.0f);
        CHECK(wall.connectedFragmentCount() == 1);
        const size_t initialBonds = wall.intactBondCount();
        CHECK(initialBonds == 12);

        // Detonate explosion right next to center chunk!
        wall.applyExplosion({0.9, 1.4, -0.4}, 60.0f, 4.0f);

        for (int f = 0; f < 90; ++f) {
            world.step(1.0f / 60.0f);
        }

        CHECK(wall.intactBondCount() < initialBonds);
        CHECK(wall.connectedFragmentCount() > 1);
    }

    if (gFailures == 0) {
        std::cout << "[PASS] SystemsRegression\n";
        return 0;
    }
    return 1;
}
