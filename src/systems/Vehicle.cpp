#include <CyInsightLib/Macros.hpp>
#include "cyphys/systems/Vehicle.h"
#include "cyphys/world/SavedState.h"

#include <cmath>
#include <utility>

namespace cyphys {

namespace {

cyskalyr::DVec3 centerOfMass(const BodyStorage& bodies, uint32_t i) noexcept {
    return bodies.positionAt(i) + cyskalyr::DVec3(cyskalyr::rotate(bodies.rotationAt(i), bodies.localCom[i]));
}

cyskalyr::Vec3 velocityAt(const BodyStorage& bodies, uint32_t i, const cyskalyr::DVec3& point) noexcept {
    if (bodies.motionType[i] == MotionType::Static) return cyskalyr::Vec3::zero();
    const cyskalyr::Vec3 r = cyskalyr::Vec3(point - centerOfMass(bodies, i));
    return bodies.linearVelocityAt(i) + cyskalyr::cross(bodies.angularVelocityAt(i), r);
}

/// How much velocity along `axis` a unit impulse along it gives to that point of the body (1/kg).
float inverseMassAlong(const BodyStorage& bodies, uint32_t i, const cyskalyr::DVec3& point, const cyskalyr::Vec3& axis) noexcept {
    if (bodies.motionType[i] != MotionType::Dynamic) return 0.0f;
    const cyskalyr::Vec3 r = cyskalyr::Vec3(point - centerOfMass(bodies, i));
    const cyskalyr::Vec3 rxa = cyskalyr::cross(r, axis);
    return bodies.invMass[i] + cyskalyr::dot(axis, cyskalyr::cross(bodies.worldInvInertia[i] * rxa, r));
}

/// The part of the impulse of a tire that a dynamic body under it receives in return: all of it, unless the body is
/// lighter there than the chassis, when it is taken as being as heavy. The forces of the tires are computed ahead of
/// the step, without knowing what holds the body: they would throw a plank back and forth under a car, and a car
/// braking on it would no more stop than on ice.
float groundShare(float chassisInvMass, float groundInvMass) noexcept {
    return groundInvMass > chassisInvMass ? chassisInvMass / groundInvMass : 1.0f;
}

} // namespace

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
    const float fwdSpeed = forwardSpeed() - groundSpeed_; // the wheels turn with the speed relative to the ground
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
    qf.complexity = QueryComplexity::Complex;
    qf.filter = {CollisionChannel::Vehicle, kAllChannelsMask, kNoChannelsMask};
    qf.ignoreBody = desc_.chassisBody;

    // 2. Raycast suspension pass for all wheels
    const auto& bodies = std::as_const(world_).bodies();
    const uint32_t ci = desc_.chassisBody.index;
    float groundSpeed = 0.0f;
    int groundedCount = 0;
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
            ws.groundBody = hit.bodyId;
            ws.groundVelocity = velocityAt(bodies, hit.bodyId.index, hit.position);
            groundSpeed += cyskalyr::dot(ws.groundVelocity, cyskalyr::rotate(chassisTf.rotation, cyskalyr::Vec3::unitX()));
            ++groundedCount;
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
            ws.groundBody = BodyId::invalid();
            ws.groundVelocity = cyskalyr::Vec3::zero();
        }
    }
    if (groundedCount > 0) {
        groundSpeed_ = groundSpeed / static_cast<float>(groundedCount);
    }

    const cyskalyr::DVec3 com = centerOfMass(bodies, ci);
    const auto wheelLoad = [this](size_t i) noexcept { // suspension and anti-roll bar
        const auto& wd = desc_.wheels[i];
        const auto& ws = wheelStates_[i];
        if (wd.antiRollPairIndex < 0 || static_cast<size_t>(wd.antiRollPairIndex) >= wheelStates_.size()) {
            return ws.suspensionForce;
        }
        const float pairComp = wheelStates_[static_cast<size_t>(wd.antiRollPairIndex)].compression;
        const float antiRollF = (ws.compression - pairComp) * desc_.antiRollStiffness;
        return cyskalyr::clamp(ws.suspensionForce + antiRollF, 0.0f, wd.maxSuspensionForce);
    };

    // 3. Anti-roll bar + tire longitudinal & lateral friction circle impulses
    for (size_t i = 0; i < desc_.wheels.size(); ++i) {
        const auto& wd = desc_.wheels[i];
        auto& ws = wheelStates_[i];
        if (!ws.inContact) continue;

        const float suspF = wheelLoad(i);

        // Apply suspension normal impulse
        world_.applyImpulseAtPoint(desc_.chassisBody, ws.contactNormal * (suspF * dt), ws.contactPoint);
        const bool dynamicGround = bodies.motionType[ws.groundBody.index] == MotionType::Dynamic;

        // Compute wheel contact velocity (relative to the ground) & steered wheel frame
        const cyskalyr::Vec3 r = cyskalyr::Vec3(ws.contactPoint - com);
        const cyskalyr::Vec3 wheelVel = chassisVel + cyskalyr::cross(chassisAngVel, r) - ws.groundVelocity;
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
        if (dynamicGround) {
            const cyskalyr::Vec3 along = cyskalyr::normalizeOr(tireForce, fwdPlane, 1e-6f);
            const float share = groundShare(
                inverseMassAlong(bodies, ci, ws.contactPoint, along),
                inverseMassAlong(bodies, ws.groundBody.index, ws.contactPoint, along));
            world_.applyImpulseAtPoint(ws.groundBody, tireForce * (-dt * share), ws.contactPoint);
        }

        ws.longitudinalAxis = fwdPlane;
        ws.brakeImpulseLimit = (brakeAmt > 0.0f)
            ? (cyskalyr::min)(desc_.maxBrakeTorque * brakeAmt / (cyskalyr::max)(wd.wheelRadius, 10.0f),
                        wd.tireGripLongitudinal * suspF) * dt
            : 0.0f;
    }

    // 4. Brakes as a velocity constraint (sequential impulses with accumulated clamping): each braked wheel
    //    drives the longitudinal velocity of its contact point to that of the ground *after* this step's gravity, so a
    //    stopped car is held statically on a slope and a moving one decelerates without overshooting into
    //    reverse. The impulse is bounded by the brake torque and by the tire grip (static friction).
    for (auto& ws : wheelStates_) {
        ws.brakeImpulse = 0.0f;
    }
    if (brakeAmt > 0.0f) {
        if (bodies.invMass[ci] > 0.0f) {
            const cyskalyr::Vec3 gravityDv = world_.gravity() * dt;
            constexpr int kBrakeIterations = 4;
            for (int it = 0; it < kBrakeIterations; ++it) {
                for (auto& ws : wheelStates_) {
                    if (!ws.inContact || ws.brakeImpulseLimit <= 0.0f) continue;
                    const cyskalyr::Vec3 r = cyskalyr::Vec3(ws.contactPoint - com);
                    const cyskalyr::Vec3& axis = ws.longitudinalAxis;
                    const uint32_t gi = ws.groundBody.index;
                    const float kChassis = inverseMassAlong(bodies, ci, ws.contactPoint, axis);
                    if (kChassis <= 1e-12f) continue;
                    const float kGround = inverseMassAlong(bodies, gi, ws.contactPoint, axis);
                    const float share = groundShare(kChassis, kGround);
                    const float k = kChassis + kGround * share;
                    const cyskalyr::Vec3 v = world_.getBodyLinearVelocity(desc_.chassisBody);
                    const cyskalyr::Vec3 w = world_.getBodyAngularVelocity(desc_.chassisBody);
                    const float err = cyskalyr::dot(v + cyskalyr::cross(w, r) + gravityDv - velocityAt(bodies, gi, ws.contactPoint), axis);
                    const float oldImp = ws.brakeImpulse;
                    ws.brakeImpulse = cyskalyr::clamp(oldImp - err / k, -ws.brakeImpulseLimit, ws.brakeImpulseLimit);
                    const float dImp = ws.brakeImpulse - oldImp;
                    if (dImp != 0.0f) {
                        world_.applyImpulseAtPoint(desc_.chassisBody, axis * dImp, ws.contactPoint);
                        world_.applyImpulseAtPoint(ws.groundBody, axis * (-dImp * share), ws.contactPoint);
                    }
                }
            }
        }
    }

    // 5. The load of the wheels on the dynamic bodies under them. Last: it also turns a loose body, which the contacts
    //    of that body then prevent, and the brakes would take that for a motion of the ground.
    for (size_t i = 0; i < wheelStates_.size(); ++i) {
        const auto& ws = wheelStates_[i];
        if (!ws.inContact) continue;
        const float k = inverseMassAlong(bodies, ws.groundBody.index, ws.contactPoint, ws.contactNormal);
        if (k <= 0.0f) continue;
        // The spring pushes the ground no further in a step than it is compressed.
        const float impulse = (cyskalyr::min)(wheelLoad(i) * dt, ws.compression / (dt * k));
        world_.applyImpulseAtPoint(ws.groundBody, ws.contactNormal * -impulse, ws.contactPoint);
    }
}

namespace {

constexpr uint32_t kVehicleState = 0x4C434856u; // "VHCL"

/// The fields of a wheel, in the order of a saved state: written by a StateWriter, read by a StateReader.
template <typename Archive, typename Wheel>
void visitWheel(Archive& ar, Wheel& w) {
    ar(w.inContact);
    ar(w.compression);
    ar(w.prevCompression);
    ar(w.suspensionForce);
    ar(w.steerAngle);
    ar(w.spinAngle);
    ar(w.angularVelocity);
    ar(w.contactPoint);
    ar(w.contactNormal);
    ar(w.groundBody);
    ar(w.groundVelocity);
    ar(w.longitudinalAxis);
    ar(w.brakeImpulseLimit);
    ar(w.brakeImpulse);
}

} // namespace

void VehicleController::saveState(StateWriter& out) const {
    out.begin(kVehicleState);
    out(engineRpm_);
    out(static_cast<int32_t>(currentGear_));
    out(groundSpeed_);
    out(static_cast<uint32_t>(wheelStates_.size()));
    for (const WheelState& wheel : wheelStates_) {
        visitWheel(out, wheel);
    }
}

Status VehicleController::restoreState(StateReader& in) {
    float rpm = 0.0f;
    int32_t gear = 0;
    float groundSpeed = 0.0f;
    uint32_t count = 0;
    if (in.begin(kVehicleState)) {
        in(rpm);
        in(gear);
        in(groundSpeed);
        in(count);
        const int32_t gears = static_cast<int32_t>(desc_.gearRatios.size());
        if (count != wheelStates_.size() || gear < 1 || gear > (cyskalyr::max)(gears, 1)) in.fail();
    }
    std::vector<WheelState> wheels(in.ok() ? count : 0u);
    for (WheelState& wheel : wheels) {
        visitWheel(in, wheel);
    }
    if (in.ok()) {
        engineRpm_ = rpm;
        currentGear_ = gear;
        groundSpeed_ = groundSpeed;
        wheelStates_ = std::move(wheels);
    }
    return in.status();
}

} // namespace cyphys
