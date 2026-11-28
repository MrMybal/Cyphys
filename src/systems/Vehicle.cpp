#include "cyphys/systems/Vehicle.h"

#include <cmath>

namespace cyphys {

VehicleController::VehicleController(PhysicsWorld& world, const VehicleDesc& desc)
    : world_(world), desc_(desc), wheelStates_(desc.wheels.size()) {}

float VehicleController::forwardSpeed() const noexcept {
    if (!world_.isBodyValid(desc_.chassisBody)) return 0.0f;
    const auto tf = world_.getBodyTransform(desc_.chassisBody);
    const Vec3 fwd = tf.rotation.rotate(Vec3::unitZ());
    return world_.getBodyLinearVelocity(desc_.chassisBody).dot(fwd);
}

void VehicleController::update(const VehicleInput& input, float dt) {
    if (dt <= math::kSmallEpsilon || !world_.isBodyValid(desc_.chassisBody) || desc_.wheels.empty()) {
        return;
    }

    const WorldTransform chassisTf = world_.getBodyTransform(desc_.chassisBody);
    const Vec3 chassisVel = world_.getBodyLinearVelocity(desc_.chassisBody);
    const Vec3 chassisAngVel = world_.getBodyAngularVelocity(desc_.chassisBody);
    const Vec3 up = chassisTf.rotation.rotate(Vec3::unitY());
    const Vec3 down = -up;

    // 1. Update simple automatic multi-gear transmission
    const float fwdSpeed = forwardSpeed();
    const int numGears = static_cast<int>(desc_.gearRatios.size());
    if (numGears > 0) {
        const float wheelOmega = math::abs(fwdSpeed) / math::max(desc_.wheels[0].wheelRadius, 0.1f);
        const float curRatio = desc_.gearRatios[static_cast<size_t>(math::clamp(static_cast<float>(currentGear_ - 1), 0.0f, static_cast<float>(numGears - 1)))]
                             * desc_.finalDriveRatio;
        engineRpm_ = math::clamp(900.0f + wheelOmega * curRatio * (60.0f / math::kTwoPi), 900.0f, 7000.0f);
        if (engineRpm_ > 5800.0f && currentGear_ < numGears) {
            ++currentGear_;
        } else if (engineRpm_ < 2000.0f && currentGear_ > 1) {
            --currentGear_;
        }
    }

    const float throttle = math::clamp(input.throttle, 0.0f, 1.0f);
    const float brake = math::clamp(input.brake, 0.0f, 1.0f);
    int drivenCount = 0;
    for (const auto& w : desc_.wheels) {
        if (w.isDriven) ++drivenCount;
    }
    const float gearRatio = (!desc_.gearRatios.empty())
        ? desc_.gearRatios[static_cast<size_t>(currentGear_ - 1)] * desc_.finalDriveRatio
        : desc_.finalDriveRatio;
    const float driveTorquePerWheel = (drivenCount > 0)
        ? (desc_.maxEngineTorque * throttle * gearRatio / static_cast<float>(drivenCount))
        : 0.0f;

    QueryFilter qf{};
    qf.complexity = QueryComplexity::Any;
    qf.filter = {CollisionChannel::Vehicle, kAllChannelsMask, kNoChannelsMask};
    qf.ignoreBody = desc_.chassisBody;

    // 2. Raycast suspension pass for all wheels
    for (size_t i = 0; i < desc_.wheels.size(); ++i) {
        const auto& wd = desc_.wheels[i];
        auto& ws = wheelStates_[i];
        ws.prevCompression = ws.compression;
        ws.steerAngle = wd.isSteerable ? input.steerAngle : 0.0f;

        const WorldPos attachWorld = chassisTf.transformPoint(wd.chassisAttachment);
        const float maxRayLen = wd.suspensionRestLength + wd.wheelRadius;
        RaycastHit hit{};
        if (world_.queries().raycast(attachWorld, down, maxRayLen, qf, hit)) {
            ws.inContact = true;
            ws.contactPoint = hit.position;
            ws.contactNormal = hit.normal.normalized(up);
            const float curLen = math::max(0.0f, hit.distance - wd.wheelRadius);
            ws.compression = math::clamp(wd.suspensionRestLength - curLen, 0.0f, wd.suspensionRestLength);
            const float compVel = (ws.compression - ws.prevCompression) / dt;
            const float rawF = wd.suspensionStiffness * ws.compression + wd.suspensionDamping * compVel;
            ws.suspensionForce = math::clamp(rawF, 0.0f, wd.maxSuspensionForce);
        } else {
            ws.inContact = false;
            ws.compression = 0.0f;
            ws.suspensionForce = 0.0f;
        }
    }

    // 3. Anti-roll bar + tire longitudinal & lateral friction circle impulses
    for (size_t i = 0; i < desc_.wheels.size(); ++i) {
        const auto& wd = desc_.wheels[i];
        auto& ws = wheelStates_[i];
        if (!ws.inContact) continue;

        float suspF = ws.suspensionForce;
        if (wd.antiRollPairIndex >= 0 && static_cast<size_t>(wd.antiRollPairIndex) < wheelStates_.size()) {
            const float pairComp = wheelStates_[static_cast<size_t>(wd.antiRollPairIndex)].compression;
            const float antiRollF = (ws.compression - pairComp) * desc_.antiRollStiffness;
            suspF = math::clamp(suspF + antiRollF, 0.0f, wd.maxSuspensionForce);
        }

        // Apply suspension normal impulse
        world_.applyImpulseAtPoint(desc_.chassisBody, ws.contactNormal * (suspF * dt), ws.contactPoint);

        // Compute wheel contact velocity & steered wheel frame
        const Vec3 r = (ws.contactPoint - chassisTf.position).toFloat();
        const Vec3 wheelVel = chassisVel + chassisAngVel.cross(r);
        const Quat steerQ = Quat::fromAxisAngle(Vec3::unitY(), ws.steerAngle);
        const Vec3 wheelFwd = (chassisTf.rotation * steerQ).rotate(Vec3::unitZ());
        const Vec3 wheelRight = (chassisTf.rotation * steerQ).rotate(Vec3::unitX());

        // Project axes onto contact plane
        const Vec3 fwdPlane = (wheelFwd - ws.contactNormal * wheelFwd.dot(ws.contactNormal)).normalized(wheelFwd);
        const Vec3 rightPlane = (wheelRight - ws.contactNormal * wheelRight.dot(ws.contactNormal)).normalized(wheelRight);

        const float vLong = wheelVel.dot(fwdPlane);
        const float vLat = wheelVel.dot(rightPlane);

        ws.angularVelocity = vLong / math::max(wd.wheelRadius, 0.1f);
        ws.spinAngle += ws.angularVelocity * dt;

        // Longitudinal force: drive torque + brake/handbrake + rolling resistance
        float fLong = 0.0f;
        if (wd.isDriven) {
            fLong += driveTorquePerWheel / math::max(wd.wheelRadius, 0.1f);
        }
        const float brakeAmt = input.handbrake ? 1.0f : brake;
        if (brakeAmt > 0.0f && math::abs(vLong) > 0.05f) {
            const float sign = (vLong > 0.0f) ? -1.0f : 1.0f;
            fLong += sign * (desc_.maxBrakeTorque * brakeAmt / math::max(wd.wheelRadius, 0.1f));
        } else if (throttle <= 0.01f) {
            fLong -= vLong * 35.0f; // mild rolling drag
        }

        // Lateral cornering force opposing sideways slip
        const float lateralGrip = input.handbrake ? (wd.tireGripLateral * 0.35f) : wd.tireGripLateral;
        float fLat = -vLat * suspF * 2.5f;

        // Clamp combined tire force to friction ellipse
        const float maxLong = math::max(wd.tireGripLongitudinal * suspF, 1.0f);
        const float maxLat = math::max(lateralGrip * suspF, 1.0f);
        const float ell = (fLong / maxLong) * (fLong / maxLong) + (fLat / maxLat) * (fLat / maxLat);
        if (ell > 1.0f) {
            const float inv = 1.0f / std::sqrt(ell);
            fLong *= inv;
            fLat *= inv;
        }

        const Vec3 tireForce = fwdPlane * fLong + rightPlane * fLat;
        world_.applyImpulseAtPoint(desc_.chassisBody, tireForce * dt, ws.contactPoint);
    }
}

} // namespace cyphys
