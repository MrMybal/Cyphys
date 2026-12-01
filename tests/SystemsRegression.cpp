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

        // Ground floor (top at Z = 0)
        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{4000.0f, 4000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        (void)world.createBody(floorDesc);

        // A 25 cm high step at Y = 200..400
        cyphys::BodyDesc stepDesc;
        stepDesc.motionType = cyphys::MotionType::Static;
        stepDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{300.0f, 100.0f, 12.5f});
        stepDesc.transform.translation = {0.0, 300.0, 12.5};
        (void)world.createBody(stepDesc);

        // A dynamic crate at Y = 480 to be pushed
        cyphys::BodyDesc crateDesc;
        crateDesc.motionType = cyphys::MotionType::Dynamic;
        crateDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{40.0f, 40.0f, 40.0f});
        crateDesc.transform.translation = {0.0, 480.0, 40.0};
        crateDesc.massOverride = 5.0f;
        auto crate = world.createBody(crateDesc);

        cyphys::CharacterSettings cSet;
        cSet.radius = 35.0f;
        cSet.halfHeight = 55.0f; // total bottom is 90 cm below center
        cSet.stepUpHeight = 35.0f;
        cyphys::CharacterController character(world, {0.0, 0.0, 95.0}, cSet);

        // Walk right (+Y) across floor, climb step at Y=200..400, and push crate!
        for (int f = 0; f < 140; ++f) {
            character.update({0.0f, 300.0f, 0.0f}, 1.0f / 60.0f);
            world.step(1.0f / 60.0f);
        }

        CHECK(cyskalyr::isFinite(character.position()));
        CHECK(character.position().y > 350.0);
        CHECK(world.getBodyTransform(crate).translation.y > 500.0); // pushed dynamic crate!
        // Standing on the crate must not push it: the push fed back into the carry and the crate ran away
        // (above 900 cm/s at frame 140). One push from the side, then friction slows it down.
        CHECK(cyskalyr::length(world.getBodyLinearVelocity(crate)) < 500.0f);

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
        platDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{300.0f, 300.0f, 25.0f});
        platDesc.transform.translation = {0.0, 0.0, -25.0};
        platDesc.linearVelocity = {0.0f, 400.0f, 0.0f};
        (void)platWorld.createBody(platDesc);

        cyphys::CharacterController rider(platWorld, {0.0, 0.0, 92.0}, cSet);
        for (int f = 0; f < 60; ++f) {
            rider.update({0.0f, 0.0f, 0.0f}, 1.0f / 60.0f);
            platWorld.step(1.0f / 60.0f);
        }
        // Rider stood still locally but was carried ~400 cm by moving platform!
        CHECK(rider.position().y > 350.0 && rider.position().y < 450.0);
    }

    // 2. Ragdoll: articulated 5-bone skeleton with ConeTwist motor pose drive & limp fall (zero NaN)
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{2000.0f, 2000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        (void)world.createBody(floorDesc);

        auto torsoShape = std::make_shared<cyphys::CapsuleShape>(20.0f, 30.0f);
        auto limbShape = std::make_shared<cyphys::CapsuleShape>(10.0f, 25.0f);

        // Joint frames: twist axis (frame X) along the bone's +Y (right), swing axes along its +Z and +X.
        const cyskalyr::Quat jointFrame{0.5f, 0.5f, 0.5f, 0.5f};

        std::vector<cyphys::RagdollBoneDesc> bones(5);
        // 0: pelvis/root
        bones[0].name = "Pelvis";
        bones[0].parentIndex = -1;
        bones[0].shape = torsoShape;
        bones[0].initialTransform.translation = {0.0, 0.0, 200.0};
        bones[0].mass = 15.0f;

        // 1: chest
        bones[1].name = "Chest";
        bones[1].parentIndex = 0;
        bones[1].shape = torsoShape;
        bones[1].initialTransform.translation = {0.0, 0.0, 270.0};
        bones[1].parentAnchor = {{0.0f, 0.0f, 35.0f}, jointFrame};
        bones[1].childAnchor = {{0.0f, 0.0f, -35.0f}, jointFrame};
        bones[1].mass = 12.0f;

        // 2: head
        bones[2].name = "Head";
        bones[2].parentIndex = 1;
        bones[2].shape = std::make_shared<cyphys::SphereShape>(15.0f);
        bones[2].initialTransform.translation = {0.0, 0.0, 325.0};
        bones[2].parentAnchor = {{0.0f, 0.0f, 35.0f}, jointFrame};
        bones[2].childAnchor = {{0.0f, 0.0f, -20.0f}, jointFrame};
        bones[2].mass = 4.0f;

        // 3 & 4: left/right legs
        bones[3].name = "LeftLeg";
        bones[3].parentIndex = 0;
        bones[3].shape = limbShape;
        bones[3].initialTransform.translation = {0.0, -20.0, 130.0};
        bones[3].parentAnchor = {{0.0f, -20.0f, -35.0f}, jointFrame};
        bones[3].childAnchor = {{0.0f, 0.0f, 35.0f}, jointFrame};
        bones[3].mass = 7.0f;

        bones[4] = bones[3];
        bones[4].name = "RightLeg";
        bones[4].initialTransform.translation = {0.0, 20.0, 130.0};
        bones[4].parentAnchor.translation = {0.0f, 20.0f, -35.0f};

        cyphys::Ragdoll ragdoll(world, joints);
        CHECK(ragdoll.build(bones));
        ragdoll.driveToPose({
            cyskalyr::Quat::identity(),
            cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitX(), 0.1f),
            cyskalyr::Quat::identity(),
            cyskalyr::Quat::identity(),
            cyskalyr::Quat::identity(),
        });

        for (int f = 0; f < 90; ++f) {
            if (f == 45) ragdoll.setMotorsEnabled(false);
            world.step(1.0f / 60.0f);
        }
        CHECK(ragdoll.isFinite());
        CHECK(ragdoll.boneTransform(0).translation.z > -20.0 && ragdoll.boneTransform(0).translation.z < 300.0);
    }

    // 3. VehicleController: 4-wheel suspension support, acceleration, steering, anti-roll, transmission
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc roadDesc;
        roadDesc.motionType = cyphys::MotionType::Static;
        roadDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{20000.0f, 20000.0f, 100.0f});
        roadDesc.transform.translation = {0.0, 0.0, -100.0};
        (void)world.createBody(roadDesc);

        cyphys::BodyDesc chassisDesc;
        chassisDesc.motionType = cyphys::MotionType::Dynamic;
        chassisDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{200.0f, 90.0f, 35.0f});
        chassisDesc.transform.translation = {0.0, 0.0, 90.0};
        chassisDesc.massOverride = 1200.0f;
        chassisDesc.allowSleep = false;
        auto chassis = world.createBody(chassisDesc);

        cyphys::VehicleDesc vDesc;
        vDesc.chassisBody = chassis;
        const cyskalyr::Vec3 attach[4] = {
            { 130.0f, -85.0f, -20.0f}, // FL (0)
            { 130.0f,  85.0f, -20.0f}, // FR (1)
            {-130.0f, -85.0f, -20.0f}, // RL (2)
            {-130.0f,  85.0f, -20.0f}, // RR (3)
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

        const auto pos = world.getBodyTransform(chassis).translation;
        CHECK(cyskalyr::isFinite(pos));
        CHECK(pos.z > 40.0 && pos.z < 130.0); // suspension holds chassis cleanly off ground!
        CHECK(vehicle.forwardSpeed() > 500.0f); // accelerated smoothly!
        CHECK(std::fabs(pos.y) > 50.0); // steered!
        CHECK(vehicle.engineRpm() > 900.0f);
    }

    // 4. XPBD SoftBody (Cloth draped over a dynamic/static sphere + bidirectional coupling)
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc sphereDesc;
        sphereDesc.motionType = cyphys::MotionType::Static;
        sphereDesc.shape = std::make_shared<cyphys::SphereShape>(60.0f);
        sphereDesc.transform.translation = {100.0, 100.0, -70.0};
        (void)world.createBody(sphereDesc);

        cyphys::XpbdSoftBody cloth({0.0, 0.0, 20.0});
        cloth.buildClothGrid(8, 8, 30.0f, 0.1f, 0.0001f, 0.005f, true);

        for (int f = 0; f < 120; ++f) {
            cloth.step(world, 1.0f / 60.0f);
            world.step(1.0f / 60.0f);
        }

        CHECK(cloth.allFinite());
        // Top row remained pinned at Z=20; bottom row draped down under gravity!
        CHECK(std::fabs(cloth.particleWorldPosition(0).z - 20.0) < 1e-2);
        CHECK(cloth.particleWorldPosition(63).z < -50.0);
    }

    // 5. Destruction: FractureCluster splits into multiple fragments on explosion!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cyphys::PhysicsWorld world(cfg);
        cyphys::JointManager joints(world);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{3000.0f, 3000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        (void)world.createBody(floorDesc);

        // A one-chunk-thick wall: 3 chunks along Y (right) by 3 along Z (up).
        cyphys::FractureCluster wall(world, joints);
        wall.buildBoxGrid({0.0, 0.0, 50.0}, 1, 3, 3, {45.0f, 45.0f, 45.0f}, 2.0f, 25000.0f, 2.5e6f);
        CHECK(wall.connectedFragmentCount() == 1);
        const size_t initialBonds = wall.intactBondCount();
        CHECK(initialBonds == 12);

        // Detonate explosion right next to center chunk!
        wall.applyExplosion({-40.0, 90.0, 140.0}, 6000.0f, 400.0f);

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
