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
    road.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{20000.0f, 20000.0f, 100.0f});
    road.transform.translation = {0.0, 0.0, -100.0};
    (void)world.createBody(road);

    // 1. 4-wheel Vehicle (chassis frame: +X forward, +Y right, +Z up)
    cyphys::BodyDesc chassisDesc;
    chassisDesc.motionType = cyphys::MotionType::Dynamic;
    chassisDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{200.0f, 90.0f, 35.0f});
    chassisDesc.transform.translation = {0.0, 0.0, 90.0};
    chassisDesc.massOverride = 1200.0f;
    chassisDesc.allowSleep = false;
    auto chassis = world.createBody(chassisDesc);

    cyphys::VehicleDesc vDesc;
    vDesc.chassisBody = chassis;
    const cyskalyr::Vec3 attach[4] = {{130.0f, -85.0f, -20.0f}, {130.0f, 85.0f, -20.0f}, {-130.0f, -85.0f, -20.0f}, {-130.0f, 85.0f, -20.0f}};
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

    // 2. 3-bone active Ragdoll next to the vehicle. The joint twist axis is the anchor frame's local X:
    //    the frame rotation C maps it onto +Z (up the spine).
    const cyskalyr::Quat spineFrame{0.5f, 0.5f, 0.5f, 0.5f};
    std::vector<cyphys::RagdollBoneDesc> bones(3);
    bones[0].name = "Pelvis";
    bones[0].shape = std::make_shared<cyphys::CapsuleShape>(18.0f, 25.0f);
    bones[0].initialTransform.translation = {0.0, 600.0, 150.0};
    bones[0].mass = 15.0f;

    bones[1].name = "Chest";
    bones[1].parentIndex = 0;
    bones[1].shape = std::make_shared<cyphys::CapsuleShape>(18.0f, 25.0f);
    bones[1].initialTransform.translation = {0.0, 600.0, 210.0};
    bones[1].parentAnchor = {{0.0f, 0.0f, 30.0f}, spineFrame};
    bones[1].childAnchor = {{0.0f, 0.0f, -30.0f}, spineFrame};
    bones[1].mass = 12.0f;

    bones[2].name = "Head";
    bones[2].parentIndex = 1;
    bones[2].shape = std::make_shared<cyphys::SphereShape>(15.0f);
    bones[2].initialTransform.translation = {0.0, 600.0, 260.0};
    bones[2].parentAnchor = {{0.0f, 0.0f, 30.0f}, spineFrame};
    bones[2].childAnchor = {{0.0f, 0.0f, -20.0f}, spineFrame};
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
              << " cm/s, gear=" << vehicle.currentGear() << ", RPM=" << vehicle.engineRpm() << "\n"
              << "  Ragdoll pelvis Z=" << ragdoll.boneTransform(0).translation.z
              << " cm, finite=" << (ragdoll.isFinite() ? "YES" : "NO") << "\n";
    return ragdoll.isFinite() ? 0 : 1;
}
