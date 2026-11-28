#include "cyphys/Cyphys.h"

#include <iomanip>
#include <iostream>
#include <vector>

int main() {
    cyphys::PhysicsWorldConfig cfg;
    cfg.workerThreads = 2;
    cyphys::PhysicsWorld world(cfg);
    cyphys::JointManager joints(world);

    cyphys::BodyDesc road;
    road.motionType = cyphys::MotionType::Static;
    road.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{200.0f, 1.0f, 200.0f});
    road.transform.position = {0.0, -1.0, 0.0};
    (void)world.createBody(road);

    // 1. 4-wheel Vehicle
    cyphys::BodyDesc chassisDesc;
    chassisDesc.motionType = cyphys::MotionType::Dynamic;
    chassisDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.9f, 0.35f, 2.0f});
    chassisDesc.transform.position = {0.0, 0.9, 0.0};
    chassisDesc.massOverride = 1200.0f;
    chassisDesc.allowSleep = false;
    auto chassis = world.createBody(chassisDesc);

    cyphys::VehicleDesc vDesc;
    vDesc.chassisBody = chassis;
    const cyphys::Vec3 attach[4] = {{-0.85f, -0.2f, 1.3f}, {0.85f, -0.2f, 1.3f}, {-0.85f, -0.2f, -1.3f}, {0.85f, -0.2f, -1.3f}};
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

    // 2. 3-bone active Ragdoll next to the vehicle
    std::vector<cyphys::RagdollBoneDesc> bones(3);
    bones[0].name = "Pelvis";
    bones[0].shape = std::make_shared<cyphys::CapsuleShape>(0.18f, 0.25f);
    bones[0].initialTransform.position = {6.0, 1.5, 0.0};
    bones[0].mass = 15.0f;

    bones[1].name = "Chest";
    bones[1].parentIndex = 0;
    bones[1].shape = std::make_shared<cyphys::CapsuleShape>(0.18f, 0.25f);
    bones[1].initialTransform.position = {6.0, 2.1, 0.0};
    bones[1].parentAnchor.position = {0.0f, 0.3f, 0.0f};
    bones[1].childAnchor.position = {0.0f, -0.3f, 0.0f};
    bones[1].mass = 12.0f;

    bones[2].name = "Head";
    bones[2].parentIndex = 1;
    bones[2].shape = std::make_shared<cyphys::SphereShape>(0.15f);
    bones[2].initialTransform.position = {6.0, 2.6, 0.0};
    bones[2].parentAnchor.position = {0.0f, 0.3f, 0.0f};
    bones[2].childAnchor.position = {0.0f, -0.2f, 0.0f};
    bones[2].mass = 4.0f;

    cyphys::Ragdoll ragdoll(world, joints);
    ragdoll.build(bones);

    cyphys::VehicleInput inp{0.8f, 0.0f, 0.05f, false};
    for (int f = 0; f < 120; ++f) {
        vehicle.update(inp, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }

    std::cout << "RagdollAndVehicleDemo (120 frames):\n"
              << "  Vehicle speed=" << std::fixed << std::setprecision(2) << vehicle.forwardSpeed()
              << " m/s, gear=" << vehicle.currentGear() << ", RPM=" << vehicle.engineRpm() << "\n"
              << "  Ragdoll pelvis Y=" << ragdoll.boneTransform(0).position.y
              << ", finite=" << (ragdoll.isFinite() ? "YES" : "NO") << "\n";
    return ragdoll.isFinite() ? 0 : 1;
}
