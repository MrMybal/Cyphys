#pragma once

#include "cyphys/core/Types.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <cstdint>

namespace cyphys {

enum class JointType : uint8_t {
    Fixed = 0,
    Point = 1,
    Distance = 2,
    Hinge = 3,
    Slider = 4,
    ConeTwist = 5,
    SixDof = 6,
};

enum class AxisMotion : uint8_t {
    Locked = 0,
    Limited = 1,
    Free = 2,
};

/// Linear axes: limits in cm, velocity in cm/s, force in kg.cm/s^2. Angular axes: rad, rad/s, kg.cm^2/s^2.
struct AxisLimitMotor {
    AxisMotion motion = AxisMotion::Locked;
    float lowerLimit = 0.0f;
    float upperLimit = 0.0f;
    bool enableMotor = false;
    float motorTargetVelocity = 0.0f;
    float maxMotorForceOrTorque = 0.0f;
};

struct JointDesc {
    JointType type = JointType::Point;
    BodyId bodyA = BodyId::invalid();
    BodyId bodyB = BodyId::invalid();
    /// Local anchor & frame on body A (for Hinge/Slider/ConeTwist, local X axis is the primary joint axis).
    cyskalyr::RigidTransform localFrameA = cyskalyr::RigidTransform::identity();
    cyskalyr::RigidTransform localFrameB = cyskalyr::RigidTransform::identity();

    /// Break thresholds (0 = unbreakable): force in kg.cm/s^2 (1 N = 100), torque in kg.cm^2/s^2 (1 N.m = 10^4).
    float breakForce = 0.0f;
    float breakTorque = 0.0f;
    bool collideConnected = false;

    /// Soft constraint tuning (Hz & damping ratio).
    float stiffnessHertz = 25.0f;
    float dampingRatio = 1.0f;

    // Distance joint parameters, cm
    float minDistance = 0.0f;
    float maxDistance = 100.0f; // cm

    // Hinge & Slider parameters (around / along local X axis). Hinge: limits in rad, motor velocity in rad/s,
    // max motor torque in kg.cm^2/s^2. Slider: limits in cm, velocity in cm/s, max force in kg.cm/s^2.
    // The default limits (-1, 1) are radians for a hinge; set them explicitly for a slider.
    bool enableLimits = false;
    float lowerLimit = -1.0f;
    float upperLimit = 1.0f;
    bool enableMotor = false;
    float motorTargetVelocity = 0.0f;
    float maxMotorForceOrTorque = 0.0f;

    // ConeTwist / SwingTwist parameters (twist around local X, swing around local Y/Z)
    float swingLimitY = 0.785398f; // 45 deg
    float swingLimitZ = 0.785398f;
    float twistLowerLimit = -0.523599f;
    float twistUpperLimit = 0.523599f;
    bool enableAngularDrive = false;
    cyskalyr::Quat targetRelativeRotation = cyskalyr::Quat::identity();
    float driveStiffness = 1.0e6f; // kg.cm^2/s^2 per rad (100 N.m/rad)
    float driveDamping = 1.0e5f; // kg.cm^2/s per rad (10 N.m.s/rad)
    float maxDriveTorque = 1.0e7f; // kg.cm^2/s^2 (1000 N.m)

    /// Hinge and ConeTwist: the torque up to which the joint holds by friction while neither its motor nor its drive is
    /// on, in kg.cm^2/s^2. Without any, a limb that hangs swings like a pendulum and its bodies may never sleep.
    float frictionTorque = 0.0f;

    // 6-DOF per-axis controls (0=X, 1=Y, 2=Z)
    AxisLimitMotor linearAxes[3]{};
    AxisLimitMotor angularAxes[3]{};
};

} // namespace cyphys
