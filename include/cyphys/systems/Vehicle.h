#pragma once

#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>
#include "cyphys/world/PhysicsWorld.h"

#include <cstdint>
#include <vector>

namespace cyphys {

struct WheelDesc {
    cyskalyr::Vec3 chassisAttachment = cyskalyr::Vec3::zero(); // local position on the chassis, cm (chassis frame: +X forward, +Y right, +Z up)
    float suspensionRestLength = 45.0f; // cm
    float wheelRadius = 35.0f; // cm
    float suspensionStiffness = 28000.0f; // kg/s^2 (N/m)
    float suspensionDamping = 3200.0f; // kg/s (N.s/m)
    float maxSuspensionForce = 1.8e6f; // kg.cm/s^2 (18 kN)
    float tireGripLongitudinal = 1.1f;
    float tireGripLateral = 1.25f;
    bool isSteerable = false;
    bool isDriven = true;
    /// Index of opposite wheel on the same axle for anti-roll bar coupling (-1 = none).
    int32_t antiRollPairIndex = -1;
};

struct WheelState {
    bool inContact = false;
    float compression = 0.0f;
    float prevCompression = 0.0f;
    float suspensionForce = 0.0f;
    float steerAngle = 0.0f;
    float spinAngle = 0.0f;
    float angularVelocity = 0.0f;
    cyskalyr::DVec3 contactPoint = cyskalyr::DVec3::zero();
    cyskalyr::Vec3 contactNormal = cyskalyr::Vec3::unitZ();
    /// The body the wheel stands on, and its velocity at the contact point (cm/s): the tire works against it.
    BodyId groundBody = BodyId::invalid();
    cyskalyr::Vec3 groundVelocity = cyskalyr::Vec3::zero();
    /// Steered wheel forward axis projected on the contact plane (brake constraint axis).
    cyskalyr::Vec3 longitudinalAxis = cyskalyr::Vec3::unitX();
    /// Brake impulse bound for this update: min(brake torque / radius, longitudinal grip * load) * dt.
    float brakeImpulseLimit = 0.0f;
    /// Accumulated brake impulse applied during the last update (kg.cm/s, signed along longitudinalAxis).
    float brakeImpulse = 0.0f;
};

struct VehicleInput {
    float throttle = 0.0f;   // [-1..1] (negative = reverse, using VehicleDesc::reverseGearRatio)
    float brake = 0.0f;      // [0..1]
    float steerAngle = 0.0f; // radians
    bool handbrake = false;
};

struct VehicleDesc {
    BodyId chassisBody = BodyId::invalid();
    std::vector<WheelDesc> wheels;
    float maxEngineTorque = 4.2e6f; // kg.cm^2/s^2 (420 N.m)
    float maxBrakeTorque = 9.0e6f; // kg.cm^2/s^2 (900 N.m)
    float antiRollStiffness = 5000.0f; // kg/s^2 (N/m of compression difference)
    float finalDriveRatio = 3.6f;
    std::vector<float> gearRatios = {3.2f, 2.1f, 1.45f, 1.05f, 0.82f};
    /// Gear ratio used when throttle < 0 (multiplied by finalDriveRatio like the forward gears).
    float reverseGearRatio = 3.2f;
};

/// Raycast-suspension wheeled vehicle controller with multi-gear transmission, reverse, tire friction circle,
/// anti-roll bars and velocity-constraint brakes (exact stop and static hold on slopes, limited by brake
/// torque and tire grip). Tires and brakes work against the velocity of the body under each wheel, and a dynamic
/// body receives the opposite of the forces of the wheels: a car rides a ferry, weighs on a raft, pushes it back.
class VehicleController {
public:
    VehicleController(PhysicsWorld& world, const VehicleDesc& desc);

    void update(const VehicleInput& input, float dt);

    [[nodiscard]] const std::vector<WheelState>& wheelStates() const noexcept { return wheelStates_; }
    [[nodiscard]] float engineRpm() const noexcept { return engineRpm_; }
    [[nodiscard]] int currentGear() const noexcept { return currentGear_; }
    [[nodiscard]] float forwardSpeed() const noexcept;

    /// See SavedState: the wheels, the engine and the gear, to restore in a vehicle with as many wheels; the chassis is
    /// in the state of the world. A restore that fails changes nothing.
    void saveState(StateWriter& out) const;
    [[nodiscard]] Status restoreState(StateReader& in);

private:
    PhysicsWorld& world_;
    VehicleDesc desc_;
    std::vector<WheelState> wheelStates_;
    float engineRpm_ = 900.0f;
    int currentGear_ = 1;
    float groundSpeed_ = 0.0f; // of what the wheels stood on last, along the chassis' forward axis
};

} // namespace cyphys
