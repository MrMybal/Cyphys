#pragma once

#include "cyphys/core/Types.h"
#include "cyphys/math/Quat.h"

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
    Transform localFrameA = Transform::identity();
    Transform localFrameB = Transform::identity();

    /// Break thresholds (0 = unbreakable).
    float breakForce = 0.0f;
    float breakTorque = 0.0f;
    bool collideConnected = false;

    /// Soft constraint tuning (Hz & damping ratio).
    float stiffnessHertz = 25.0f;
    float dampingRatio = 1.0f;

    // Distance joint parameters
    float minDistance = 0.0f;
    float maxDistance = 1.0f;

    // Hinge & Slider parameters (around / along local X axis)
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
    Quat targetRelativeRotation = Quat::identity();
    float driveStiffness = 100.0f;
    float driveDamping = 10.0f;
    float maxDriveTorque = 1000.0f;

    // 6-DOF per-axis controls (0=X, 1=Y, 2=Z)
    AxisLimitMotor linearAxes[3]{};
    AxisLimitMotor angularAxes[3]{};
};

} // namespace cyphys
