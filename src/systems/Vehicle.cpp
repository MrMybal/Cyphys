#include <CyInsightLib/Macros.hpp>
#include "cyphys/systems/Vehicle.h"

#include <cmath>
#include <utility>

namespace cyphys {

VehicleController::VehicleController(PhysicsWorld& world, const VehicleDesc& desc)
    : world_(world), desc_(desc), wheelStates_(desc.wheels.size()) {}

float VehicleController::forwardSpeed() const noexcept {
    if (!world_.isBodyValid(desc_.chassisBody)) return 0.0f;
    const auto tf = world_.getBodyTransform(desc_.chassisBody);
    const cyskalyr::Vec3 fwd = cyskalyr::rotate(tf.rotation, cyskalyr::Vec3::unitX()); // the chassis' forward axis
    return cyskalyr::dot(world_.getBodyLinearVelocity(desc_.chassisBody), fwd);
}

void VehicleController::update(const VehicleInput& input, float dt) {
    CYI_SCOPE("Cyphys/Vehicle/update");
    if (dt <= 1e-12f || !world_.isBodyValid(desc_.chassisBody) || desc_.wheels.empty()) {
        return;
    }

    const cyskalyr::WorldRigidTransform chassisTf = world_.getBodyTransform(desc_.chassisBody);
    const cyskalyr::Vec3 chassisVel = world_.getBodyLinearVelocity(desc_.chassisBody);
    const cyskalyr::Vec3 chassisAngVel = world_.getBodyAngularVelocity(desc_.chassisBody);
    const cyskalyr::Vec3 up = cyskalyr::rotate(chassisTf.rotation, cyskalyr::Vec3::unitZ());
    const cyskalyr::Vec3 down = -up;

    const float throttle = cyskalyr::clamp(input.throttle, -1.0f, 1.0f);
    const bool reversing = throttle < 0.0f;

    // 1. Update simple automatic multi-gear transmission
    const float fwdSpeed = forwardSpeed();
    const int numGears = static_cast<int>(desc_.gearRatios.size());
    if (reversing) {
        currentGear_ = 1;
        const float wheelOmega = cyskalyr::abs(fwdSpeed) / (cyskalyr::max)(desc_.wheels[0].wheelRadius, 10.0f);
        engineRpm_ = cyskalyr::clamp(900.0f + wheelOmega * desc_.reverseGearRatio * desc_.finalDriveRatio * (60.0f / cyskalyr::kTwoPi),
            900.0f, 7000.0f);
    } else if (numGears > 0) {
        const float wheelOmega = cyskalyr::abs(fwdSpeed) / (cyskalyr::max)(desc_.wheels[0].wheelRadius, 10.0f);
        const float curRatio = desc_.gearRatios[static_cast<size_t>(cyskalyr::clamp(static_cast<float>(currentGear_ - 1), 0.0f, static_cast<float>(numGears - 1)))]
                             * desc_.finalDriveRatio;
        engineRpm_ = cyskalyr::clamp(900.0f + wheelOmega * curRatio * (60.0f / cyskalyr::kTwoPi), 900.0f, 7000.0f);
        if (engineRpm_ > 5800.0f && currentGear_ < numGears) {
            ++currentGear_;
        } else if (engineRpm_ < 2000.0f && currentGear_ > 1) {
            --currentGear_;
        }
    }

    const float brake = cyskalyr::clamp(input.brake, 0.0f, 1.0f);
    const float brakeAmt = input.handbrake ? 1.0f : brake;
    int drivenCount = 0;
    for (const auto& w : desc_.wheels) {
        if (w.isDriven) ++drivenCount;
    }
    float gearRatio = desc_.finalDriveRatio;
    if (reversing) {
        gearRatio = desc_.reverseGearRatio * desc_.finalDriveRatio;
    } else if (!desc_.gearRatios.empty()) {
        gearRatio = desc_.gearRatios[static_cast<size_t>(currentGear_ - 1)] * desc_.finalDriveRatio;
    }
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
        const bool wasInContact = ws.inContact;
        ws.prevCompression = ws.compression;
        ws.steerAngle = wd.isSteerable ? input.steerAngle : 0.0f;

        const cyskalyr::DVec3 attachWorld = cyskalyr::transformPoint(chassisTf, wd.chassisAttachment);
        const float maxRayLen = wd.suspensionRestLength + wd.wheelRadius;
        RaycastHit hit{};
        if (world_.queries().raycast(attachWorld, down, maxRayLen, qf, hit)) {
            ws.inContact = true;
            ws.contactPoint = hit.position;
            ws.contactNormal = cyskalyr::normalizeOr(hit.normal, up, 1e-6f);
            const float curLen = (cyskalyr::max)(0.0f, hit.distance - wd.wheelRadius);
            ws.compression = cyskalyr::clamp(wd.suspensionRestLength - curLen, 0.0f, wd.suspensionRestLength);
            if (!wasInContact) {
                // First contact: no previous compression sample, so no damping spike from (c - 0) / dt.
                ws.prevCompression = ws.compression;
            }
            const float compVel = (ws.compression - ws.prevCompression) / dt;
            const float rawF = wd.suspensionStiffness * ws.compression + wd.suspensionDamping * compVel;
            ws.suspensionForce = cyskalyr::clamp(rawF, 0.0f, wd.maxSuspensionForce);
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
            suspF = cyskalyr::clamp(suspF + antiRollF, 0.0f, wd.maxSuspensionForce);
        }

        // Apply suspension normal impulse
        world_.applyImpulseAtPoint(desc_.chassisBody, ws.contactNormal * (suspF * dt), ws.contactPoint);

        // Compute wheel contact velocity & steered wheel frame
        const cyskalyr::Vec3 r = cyskalyr::Vec3(ws.contactPoint - chassisTf.translation);
        const cyskalyr::Vec3 wheelVel = chassisVel + cyskalyr::cross(chassisAngVel, r);
        // A positive steer angle turns about +Z (up), from +X (forward) toward +Y (right).
        const cyskalyr::Quat steerQ = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitZ(), ws.steerAngle);
        const cyskalyr::Vec3 wheelFwd = cyskalyr::rotate(chassisTf.rotation * steerQ, cyskalyr::Vec3::unitX());
        const cyskalyr::Vec3 wheelRight = cyskalyr::rotate(chassisTf.rotation * steerQ, cyskalyr::Vec3::unitY());

        // Project axes onto contact plane
        const cyskalyr::Vec3 fwdPlane = cyskalyr::normalizeOr(wheelFwd - ws.contactNormal * cyskalyr::dot(wheelFwd, ws.contactNormal), wheelFwd, 1e-6f);
        const cyskalyr::Vec3 rightPlane = cyskalyr::normalizeOr(wheelRight - ws.contactNormal * cyskalyr::dot(wheelRight, ws.contactNormal), wheelRight, 1e-6f);

        const float vLong = cyskalyr::dot(wheelVel, fwdPlane);
        const float vLat = cyskalyr::dot(wheelVel, rightPlane);

        ws.angularVelocity = vLong / (cyskalyr::max)(wd.wheelRadius, 10.0f); // cm
        ws.spinAngle += ws.angularVelocity * dt;

        // Longitudinal force: drive torque + rolling resistance (brakes are solved below as a velocity constraint)
        float fLong = 0.0f;
        if (wd.isDriven) {
            fLong += driveTorquePerWheel / (cyskalyr::max)(wd.wheelRadius, 10.0f);
        }
        if (brakeAmt <= 0.0f && cyskalyr::abs(throttle) <= 0.01f) {
            fLong -= vLong * 35.0f; // mild rolling drag, kg/s
        }

        // Lateral cornering force opposing sideways slip
        const float lateralGrip = input.handbrake ? (wd.tireGripLateral * 0.35f) : wd.tireGripLateral;
        float fLat = -vLat * suspF * 0.025f; // s/cm (2.5 s/m)

        // Clamp combined tire force to friction ellipse
        const float maxLong = (cyskalyr::max)(wd.tireGripLongitudinal * suspF, 100.0f); // 1 N
        const float maxLat = (cyskalyr::max)(lateralGrip * suspF, 100.0f);
        const float ell = (fLong / maxLong) * (fLong / maxLong) + (fLat / maxLat) * (fLat / maxLat);
        if (ell > 1.0f) {
            const float inv = 1.0f / cyskalyr::sqrt(ell);
            fLong *= inv;
            fLat *= inv;
        }

        const cyskalyr::Vec3 tireForce = fwdPlane * fLong + rightPlane * fLat;
        world_.applyImpulseAtPoint(desc_.chassisBody, tireForce * dt, ws.contactPoint);

        ws.longitudinalAxis = fwdPlane;
        ws.brakeImpulseLimit = (brakeAmt > 0.0f)
            ? (cyskalyr::min)(desc_.maxBrakeTorque * brakeAmt / (cyskalyr::max)(wd.wheelRadius, 10.0f),
                        wd.tireGripLongitudinal * suspF) * dt
            : 0.0f;
    }

    // 4. Brakes as a velocity constraint (sequential impulses with accumulated clamping): each braked wheel
    //    drives the longitudinal velocity of its contact point to zero *after* this step's gravity, so a
    //    stopped car is held statically on a slope and a moving one decelerates without overshooting into
    //    reverse. The impulse is bounded by the brake torque and by the tire grip (static friction).
    for (auto& ws : wheelStates_) {
        ws.brakeImpulse = 0.0f;
    }
    if (brakeAmt > 0.0f) {
        const auto& bodies = std::as_const(world_).bodies();
        const uint32_t ci = desc_.chassisBody.index;
        const float invMass = bodies.invMass[ci];
        if (invMass > 0.0f) {
            const cyskalyr::Mat3 invInertia = bodies.worldInvInertia[ci];
            const cyskalyr::DVec3 com = chassisTf.translation + cyskalyr::DVec3(cyskalyr::rotate(chassisTf.rotation, bodies.localCom[ci]));
            const cyskalyr::Vec3 gravityDv = world_.gravity() * dt;
            constexpr int kBrakeIterations = 4;
            for (int it = 0; it < kBrakeIterations; ++it) {
                for (auto& ws : wheelStates_) {
                    if (!ws.inContact || ws.brakeImpulseLimit <= 0.0f) continue;
                    const cyskalyr::Vec3 r = cyskalyr::Vec3(ws.contactPoint - com);
                    const cyskalyr::Vec3& axis = ws.longitudinalAxis;
                    const cyskalyr::Vec3 rxa = cyskalyr::cross(r, axis);
                    const float k = invMass + cyskalyr::dot(axis, cyskalyr::cross(invInertia * rxa, r));
                    if (k <= 1e-12f) continue;
                    const cyskalyr::Vec3 v = world_.getBodyLinearVelocity(desc_.chassisBody);
                    const cyskalyr::Vec3 w = world_.getBodyAngularVelocity(desc_.chassisBody);
                    const float err = cyskalyr::dot(v + cyskalyr::cross(w, r) + gravityDv, axis);
                    const float oldImp = ws.brakeImpulse;
                    ws.brakeImpulse = cyskalyr::clamp(oldImp - err / k, -ws.brakeImpulseLimit, ws.brakeImpulseLimit);
                    const float dImp = ws.brakeImpulse - oldImp;
                    if (dImp != 0.0f) {
                        world_.applyImpulseAtPoint(desc_.chassisBody, axis * dImp, ws.contactPoint);
                    }
                }
            }
        }
    }
}

} // namespace cyphys
