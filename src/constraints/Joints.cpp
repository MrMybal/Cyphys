#include "cyphys/constraints/Joints.h"
#include "cyphys/world/PhysicsWorld.h"

#include <algorithm>
#include <cmath>

namespace cyphys {

namespace {

void applyLinearImpulsePair(
    BodyStorage& bodies,
    uint32_t iA,
    uint32_t iB,
    const Vec3& rA,
    const Vec3& rB,
    const Vec3& P) noexcept {
    const float imA = bodies.invMass[iA];
    if (imA > 0.0f) {
        bodies.velX[iA] -= P.x * imA;
        bodies.velY[iA] -= P.y * imA;
        bodies.velZ[iA] -= P.z * imA;
        const Vec3 dwA = bodies.worldInvInertia[iA] * rA.cross(P);
        bodies.angVelX[iA] -= dwA.x;
        bodies.angVelY[iA] -= dwA.y;
        bodies.angVelZ[iA] -= dwA.z;
    }
    const float imB = bodies.invMass[iB];
    if (imB > 0.0f) {
        bodies.velX[iB] += P.x * imB;
        bodies.velY[iB] += P.y * imB;
        bodies.velZ[iB] += P.z * imB;
        const Vec3 dwB = bodies.worldInvInertia[iB] * rB.cross(P);
        bodies.angVelX[iB] += dwB.x;
        bodies.angVelY[iB] += dwB.y;
        bodies.angVelZ[iB] += dwB.z;
    }
}

void applyAngularImpulsePair(
    BodyStorage& bodies,
    uint32_t iA,
    uint32_t iB,
    const Vec3& tau) noexcept {
    if (bodies.invMass[iA] > 0.0f) {
        const Vec3 dwA = bodies.worldInvInertia[iA] * tau;
        bodies.angVelX[iA] -= dwA.x;
        bodies.angVelY[iA] -= dwA.y;
        bodies.angVelZ[iA] -= dwA.z;
    }
    if (bodies.invMass[iB] > 0.0f) {
        const Vec3 dwB = bodies.worldInvInertia[iB] * tau;
        bodies.angVelX[iB] += dwB.x;
        bodies.angVelY[iB] += dwB.y;
        bodies.angVelZ[iB] += dwB.z;
    }
}

float solveLinear1D(
    BodyStorage& bodies,
    uint32_t iA,
    uint32_t iB,
    const Vec3& rA,
    const Vec3& rB,
    const Vec3& axis,
    float posError,
    float targetVel,
    float h,
    float minImp,
    float maxImp,
    float& accumImp,
    bool useBias) noexcept {
    const float imA = bodies.invMass[iA];
    const float imB = bodies.invMass[iB];
    const Vec3 rnA = rA.cross(axis);
    const Vec3 rnB = rB.cross(axis);
    const float k = imA + imB
        + rnA.dot(bodies.worldInvInertia[iA] * rnA)
        + rnB.dot(bodies.worldInvInertia[iB] * rnB);
    if (k <= math::kSmallEpsilon) return 0.0f;

    const Vec3 vA = bodies.linearVelocityAt(iA) + bodies.angularVelocityAt(iA).cross(rA);
    const Vec3 vB = bodies.linearVelocityAt(iB) + bodies.angularVelocityAt(iB).cross(rB);
    const float relV = (vB - vA).dot(axis);

    const float bias = useBias ? math::clamp(-0.3f * posError / h, -15.0f, 15.0f) : 0.0f;
    float dj = (bias + targetVel - relV) / k;

    const float oldImp = accumImp;
    accumImp = math::clamp(oldImp + dj, minImp, maxImp);
    dj = accumImp - oldImp;
    if (dj != 0.0f) {
        applyLinearImpulsePair(bodies, iA, iB, rA, rB, axis * dj);
    }
    return dj;
}

float solveAngular1D(
    BodyStorage& bodies,
    uint32_t iA,
    uint32_t iB,
    const Vec3& axis,
    float angleError,
    float targetAngVel,
    float h,
    float minImp,
    float maxImp,
    float& accumImp,
    bool useBias) noexcept {
    const float k = axis.dot(bodies.worldInvInertia[iA] * axis)
                  + axis.dot(bodies.worldInvInertia[iB] * axis);
    if (k <= math::kSmallEpsilon) return 0.0f;

    const float relW = (bodies.angularVelocityAt(iB) - bodies.angularVelocityAt(iA)).dot(axis);
    const float bias = useBias ? math::clamp(-0.3f * angleError / h, -15.0f, 15.0f) : 0.0f;
    float dj = (bias + targetAngVel - relW) / k;

    const float oldImp = accumImp;
    accumImp = math::clamp(oldImp + dj, minImp, maxImp);
    dj = accumImp - oldImp;
    if (dj != 0.0f) {
        applyAngularImpulsePair(bodies, iA, iB, axis * dj);
    }
    return dj;
}

// Computes signed rotation angle error of qB relative to qA expressed in frameA's local axes.
Vec3 computeRelativeAngles(const Quat& qFrameA, const Quat& qFrameB) noexcept {
    Quat qRel = (qFrameA.conjugate() * qFrameB).normalized();
    if (qRel.w < 0.0f) {
        qRel = -qRel;
    }
    const Vec3 v{qRel.x, qRel.y, qRel.z};
    const float sinHalf = v.length();
    if (sinHalf <= math::kSmallEpsilon) {
        return v * 2.0f;
    }
    const float angle = 2.0f * math::detAtan2(sinHalf, qRel.w);
    return v * (angle / sinHalf);
}

} // namespace

JointManager::JointManager(PhysicsWorld& world) : world_(world) {
    SubstepConstraintHooks hooks{};
    hooks.prepare = [this](const Island& island, float h, bool warmStart) {
        prepareIsland(island, h, warmStart);
    };
    hooks.solveVelocity = [this](const Island& island, float h, bool useBias) {
        solveIslandVelocity(island, h, useBias);
    };
    world_.setConstraintHooks(
        [this](std::vector<std::pair<uint32_t, uint32_t>>& pairs) { collectBodyPairs(pairs); },
        std::move(hooks));
}

ConstraintId JointManager::createJoint(const JointDesc& desc) {
    if (!world_.isBodyValid(desc.bodyA) || !world_.isBodyValid(desc.bodyB) || desc.bodyA == desc.bodyB) {
        return ConstraintId::invalid();
    }

    uint32_t idx = kInvalidIndex;
    if (!freeSlots_.empty()) {
        idx = freeSlots_.back();
        freeSlots_.pop_back();
        slots_[idx].generation += 1;
        if (slots_[idx].generation == 0) slots_[idx].generation = 1;
    } else {
        idx = static_cast<uint32_t>(slots_.size());
        slots_.emplace_back();
    }

    auto& s = slots_[idx];
    s.desc = desc;
    s.alive = true;
    s.broken = false;
    s.linearImpulse = Vec3::zero();
    s.angularImpulse = Vec3::zero();
    s.distImpulse = 0.0f;
    s.motorImpulse = 0.0f;
    s.limitImpulse = 0.0f;
    s.lastForce = 0.0f;
    s.lastTorque = 0.0f;
    ++activeCount_;

    world_.wakeBody(desc.bodyA);
    world_.wakeBody(desc.bodyB);
    return ConstraintId{idx, s.generation};
}

bool JointManager::destroyJoint(ConstraintId id) {
    if (!isValid(id)) return false;
    slots_[id.index].alive = false;
    freeSlots_.push_back(id.index);
    if (activeCount_ > 0) --activeCount_;
    return true;
}

bool JointManager::isValid(ConstraintId id) const noexcept {
    return id.valid() && id.index < slots_.size()
        && slots_[id.index].alive && slots_[id.index].generation == id.generation;
}

bool JointManager::isBroken(ConstraintId id) const noexcept {
    if (!isValid(id)) return true;
    return slots_[id.index].broken;
}

float JointManager::lastLinearForce(ConstraintId id) const noexcept {
    if (!isValid(id)) return 0.0f;
    return slots_[id.index].lastForce;
}

float JointManager::lastAngularTorque(ConstraintId id) const noexcept {
    if (!isValid(id)) return 0.0f;
    return slots_[id.index].lastTorque;
}

void JointManager::setMotorTargetVelocity(ConstraintId id, float targetVel) {
    if (!isValid(id)) return;
    slots_[id.index].desc.motorTargetVelocity = targetVel;
    world_.wakeBody(slots_[id.index].desc.bodyA);
    world_.wakeBody(slots_[id.index].desc.bodyB);
}

void JointManager::setAngularDriveTarget(ConstraintId id, const Quat& targetRelRot) {
    if (!isValid(id)) return;
    slots_[id.index].desc.targetRelativeRotation = targetRelRot.normalized();
    world_.wakeBody(slots_[id.index].desc.bodyA);
    world_.wakeBody(slots_[id.index].desc.bodyB);
}

void JointManager::setAngularDriveEnabled(ConstraintId id, bool enabled) {
    if (!isValid(id)) return;
    slots_[id.index].desc.enableAngularDrive = enabled;
    world_.wakeBody(slots_[id.index].desc.bodyA);
    world_.wakeBody(slots_[id.index].desc.bodyB);
}

void JointManager::collectBodyPairs(std::vector<std::pair<uint32_t, uint32_t>>& outPairs) {
    outPairs.clear();
    activePairToSlot_.clear();
    for (uint32_t i = 0; i < static_cast<uint32_t>(slots_.size()); ++i) {
        const auto& s = slots_[i];
        if (!s.alive || s.broken) continue;
        if (!world_.isBodyValid(s.desc.bodyA) || !world_.isBodyValid(s.desc.bodyB)) continue;
        outPairs.emplace_back(s.desc.bodyA.index, s.desc.bodyB.index);
        activePairToSlot_.push_back(i);
    }
}

void JointManager::prepareIsland(const Island& island, float, bool) {
    for (uint32_t ci : island.constraintIndices) {
        if (ci >= activePairToSlot_.size()) continue;
        auto& s = slots_[activePairToSlot_[ci]];
        if (!s.alive || s.broken) continue;
        // Reset per-substep impulse accumulators for clean break-force measurement and TGS stability
        s.linearImpulse = Vec3::zero();
        s.angularImpulse = Vec3::zero();
        s.distImpulse = 0.0f;
        s.motorImpulse = 0.0f;
        s.limitImpulse = 0.0f;
    }
}

void JointManager::solveIslandVelocity(const Island& island, float h, bool useBias) {
    for (uint32_t ci : island.constraintIndices) {
        if (ci >= activePairToSlot_.size()) continue;
        auto& s = slots_[activePairToSlot_[ci]];
        if (!s.alive || s.broken) continue;
        solveSingleJoint(s, island.frame, h, useBias);
    }
}

void JointManager::solveSingleJoint(JointSlot& slot, const IslandFrame& frame, float h, bool useBias) {
    auto& bodies = world_.bodies();
    const uint32_t iA = slot.desc.bodyA.index;
    const uint32_t iB = slot.desc.bodyB.index;
    if (!bodies.alive[iA] || !bodies.alive[iB]) return;

    const Vec3 pA = frame.toLocal(bodies.positionAt(iA));
    const Vec3 pB = frame.toLocal(bodies.positionAt(iB));
    const Quat qA = bodies.rotationAt(iA);
    const Quat qB = bodies.rotationAt(iB);

    const Vec3 rA = qA.rotate(slot.desc.localFrameA.position);
    const Vec3 rB = qB.rotate(slot.desc.localFrameB.position);
    const Vec3 anchorA = pA + rA;
    const Vec3 anchorB = pB + rB;
    const Vec3 anchorDelta = anchorB - anchorA;

    const Quat qFrameA = (qA * slot.desc.localFrameA.rotation).normalized();
    const Quat qFrameB = (qB * slot.desc.localFrameB.rotation).normalized();
    const Mat3 rotFrameA = qFrameA.toMat3();

    constexpr float kInf = 1e12f;

    switch (slot.desc.type) {
    case JointType::Point: {
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitX(), anchorDelta.x, 0.0f, h, -kInf, kInf, slot.linearImpulse.x, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitY(), anchorDelta.y, 0.0f, h, -kInf, kInf, slot.linearImpulse.y, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitZ(), anchorDelta.z, 0.0f, h, -kInf, kInf, slot.linearImpulse.z, useBias);
        break;
    }

    case JointType::Fixed: {
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitX(), anchorDelta.x, 0.0f, h, -kInf, kInf, slot.linearImpulse.x, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitY(), anchorDelta.y, 0.0f, h, -kInf, kInf, slot.linearImpulse.y, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitZ(), anchorDelta.z, 0.0f, h, -kInf, kInf, slot.linearImpulse.z, useBias);
        const Vec3 angErrLocal = computeRelativeAngles(qFrameA, qFrameB);
        solveAngular1D(bodies, iA, iB, rotFrameA.c0, angErrLocal.x, 0.0f, h, -kInf, kInf, slot.angularImpulse.x, useBias);
        solveAngular1D(bodies, iA, iB, rotFrameA.c1, angErrLocal.y, 0.0f, h, -kInf, kInf, slot.angularImpulse.y, useBias);
        solveAngular1D(bodies, iA, iB, rotFrameA.c2, angErrLocal.z, 0.0f, h, -kInf, kInf, slot.angularImpulse.z, useBias);
        break;
    }

    case JointType::Distance: {
        const float dist = anchorDelta.length();
        const Vec3 dir = (dist > math::kEpsilon) ? (anchorDelta * (1.0f / dist)) : Vec3::unitY();
        if (slot.desc.minDistance >= slot.desc.maxDistance - 1e-5f) {
            solveLinear1D(bodies, iA, iB, rA, rB, dir, dist - slot.desc.maxDistance, 0.0f, h, -kInf, kInf, slot.distImpulse, useBias);
        } else if (dist > slot.desc.maxDistance) {
            solveLinear1D(bodies, iA, iB, rA, rB, dir, dist - slot.desc.maxDistance, 0.0f, h, -kInf, 0.0f, slot.distImpulse, useBias);
        } else if (dist < slot.desc.minDistance) {
            solveLinear1D(bodies, iA, iB, rA, rB, dir, dist - slot.desc.minDistance, 0.0f, h, 0.0f, kInf, slot.distImpulse, useBias);
        }
        slot.linearImpulse = dir * slot.distImpulse;
        break;
    }

    case JointType::Hinge: {
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitX(), anchorDelta.x, 0.0f, h, -kInf, kInf, slot.linearImpulse.x, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitY(), anchorDelta.y, 0.0f, h, -kInf, kInf, slot.linearImpulse.y, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitZ(), anchorDelta.z, 0.0f, h, -kInf, kInf, slot.linearImpulse.z, useBias);

        // Lock rotation around perpendicular axes Y and Z; free/limited/motored around X
        const Vec3 angErrLocal = computeRelativeAngles(qFrameA, qFrameB);
        solveAngular1D(bodies, iA, iB, rotFrameA.c1, angErrLocal.y, 0.0f, h, -kInf, kInf, slot.angularImpulse.y, useBias);
        solveAngular1D(bodies, iA, iB, rotFrameA.c2, angErrLocal.z, 0.0f, h, -kInf, kInf, slot.angularImpulse.z, useBias);

        if (slot.desc.enableMotor) {
            const float maxImp = slot.desc.maxMotorForceOrTorque * h;
            solveAngular1D(bodies, iA, iB, rotFrameA.c0, 0.0f, slot.desc.motorTargetVelocity, h, -maxImp, maxImp, slot.motorImpulse, false);
        }
        if (slot.desc.enableLimits) {
            const float angle = angErrLocal.x;
            if (angle < slot.desc.lowerLimit) {
                solveAngular1D(bodies, iA, iB, rotFrameA.c0, angle - slot.desc.lowerLimit, 0.0f, h, 0.0f, kInf, slot.limitImpulse, useBias);
            } else if (angle > slot.desc.upperLimit) {
                solveAngular1D(bodies, iA, iB, rotFrameA.c0, angle - slot.desc.upperLimit, 0.0f, h, -kInf, 0.0f, slot.limitImpulse, useBias);
            }
        }
        slot.angularImpulse.x = slot.motorImpulse + slot.limitImpulse;
        break;
    }

    case JointType::Slider: {
        // Lock perpendicular linear axes Y and Z; slide along X
        const float errY = anchorDelta.dot(rotFrameA.c1);
        const float errZ = anchorDelta.dot(rotFrameA.c2);
        solveLinear1D(bodies, iA, iB, rA, rB, rotFrameA.c1, errY, 0.0f, h, -kInf, kInf, slot.linearImpulse.y, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, rotFrameA.c2, errZ, 0.0f, h, -kInf, kInf, slot.linearImpulse.z, useBias);

        // Lock all 3 rotational axes
        const Vec3 angErrLocal = computeRelativeAngles(qFrameA, qFrameB);
        solveAngular1D(bodies, iA, iB, rotFrameA.c0, angErrLocal.x, 0.0f, h, -kInf, kInf, slot.angularImpulse.x, useBias);
        solveAngular1D(bodies, iA, iB, rotFrameA.c1, angErrLocal.y, 0.0f, h, -kInf, kInf, slot.angularImpulse.y, useBias);
        solveAngular1D(bodies, iA, iB, rotFrameA.c2, angErrLocal.z, 0.0f, h, -kInf, kInf, slot.angularImpulse.z, useBias);

        const float slidePos = anchorDelta.dot(rotFrameA.c0);
        if (slot.desc.enableMotor) {
            const float maxImp = slot.desc.maxMotorForceOrTorque * h;
            solveLinear1D(bodies, iA, iB, rA, rB, rotFrameA.c0, 0.0f, slot.desc.motorTargetVelocity, h, -maxImp, maxImp, slot.motorImpulse, false);
        }
        if (slot.desc.enableLimits) {
            if (slidePos < slot.desc.lowerLimit) {
                solveLinear1D(bodies, iA, iB, rA, rB, rotFrameA.c0, slidePos - slot.desc.lowerLimit, 0.0f, h, 0.0f, kInf, slot.limitImpulse, useBias);
            } else if (slidePos > slot.desc.upperLimit) {
                solveLinear1D(bodies, iA, iB, rA, rB, rotFrameA.c0, slidePos - slot.desc.upperLimit, 0.0f, h, -kInf, 0.0f, slot.limitImpulse, useBias);
            }
        }
        slot.linearImpulse.x = slot.motorImpulse + slot.limitImpulse;
        break;
    }

    case JointType::ConeTwist: {
        // 3 linear ball-socket constraints
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitX(), anchorDelta.x, 0.0f, h, -kInf, kInf, slot.linearImpulse.x, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitY(), anchorDelta.y, 0.0f, h, -kInf, kInf, slot.linearImpulse.y, useBias);
        solveLinear1D(bodies, iA, iB, rA, rB, Vec3::unitZ(), anchorDelta.z, 0.0f, h, -kInf, kInf, slot.linearImpulse.z, useBias);

        // Swing-Twist decomposition around local X axis
        Quat qRel = (qFrameA.conjugate() * qFrameB).normalized();
        if (qRel.w < 0.0f) qRel = -qRel;
        Quat qSwing, qTwist;
        qRel.swingTwistDecomposition(Vec3::unitX(), qSwing, qTwist);

        // Twist angle around X
        float twistAngle = 2.0f * math::detAtan2(qTwist.x, qTwist.w);
        if (twistAngle < slot.desc.twistLowerLimit) {
            solveAngular1D(bodies, iA, iB, rotFrameA.c0, twistAngle - slot.desc.twistLowerLimit, 0.0f, h, 0.0f, kInf, slot.angularImpulse.x, useBias);
        } else if (twistAngle > slot.desc.twistUpperLimit) {
            solveAngular1D(bodies, iA, iB, rotFrameA.c0, twistAngle - slot.desc.twistUpperLimit, 0.0f, h, -kInf, 0.0f, slot.angularImpulse.x, useBias);
        }

        // Swing angles around Y and Z
        const Vec3 swingVec = computeRelativeAngles(Quat::identity(), qSwing);
        const float limY = math::max(slot.desc.swingLimitY, 1e-3f);
        const float limZ = math::max(slot.desc.swingLimitZ, 1e-3f);
        const float ell = (swingVec.y / limY) * (swingVec.y / limY) + (swingVec.z / limZ) * (swingVec.z / limZ);
        if (ell > 1.0f) {
            const float invRoot = 1.0f / std::sqrt(ell);
            const float errY = swingVec.y * (1.0f - invRoot);
            const float errZ = swingVec.z * (1.0f - invRoot);
            solveAngular1D(bodies, iA, iB, rotFrameA.c1, errY, 0.0f, h, -kInf, kInf, slot.angularImpulse.y, useBias);
            solveAngular1D(bodies, iA, iB, rotFrameA.c2, errZ, 0.0f, h, -kInf, kInf, slot.angularImpulse.z, useBias);
        }

        // Optional angular motor drive toward animation pose (used by Ragdoll!)
        if (slot.desc.enableAngularDrive && slot.desc.maxDriveTorque > 0.0f) {
            const Quat targetWorld = (qFrameA * slot.desc.targetRelativeRotation).normalized();
            const Vec3 driveErr = computeRelativeAngles(targetWorld, qFrameB);
            const float maxImp = slot.desc.maxDriveTorque * h;
            for (int ax = 0; ax < 3; ++ax) {
                const Vec3 wAxis = rotFrameA.column(ax);
                const float relW = (bodies.angularVelocityAt(iB) - bodies.angularVelocityAt(iA)).dot(wAxis);
                const float desiredTau = -slot.desc.driveStiffness * driveErr[ax] - slot.desc.driveDamping * relW;
                const float imp = math::clamp(desiredTau * h, -maxImp, maxImp);
                applyAngularImpulsePair(bodies, iA, iB, wAxis * imp);
            }
        }
        break;
    }

    case JointType::SixDof: {
        const Vec3 angErrLocal = computeRelativeAngles(qFrameA, qFrameB);
        for (int ax = 0; ax < 3; ++ax) {
            const Vec3 wAxis = rotFrameA.column(ax);
            const auto& lin = slot.desc.linearAxes[ax];
            const float linErr = anchorDelta.dot(wAxis);
            if (lin.motion == AxisMotion::Locked) {
                solveLinear1D(bodies, iA, iB, rA, rB, wAxis, linErr, 0.0f, h, -kInf, kInf, slot.linearImpulse[ax], useBias);
            } else if (lin.motion == AxisMotion::Limited) {
                if (linErr < lin.lowerLimit) {
                    solveLinear1D(bodies, iA, iB, rA, rB, wAxis, linErr - lin.lowerLimit, 0.0f, h, 0.0f, kInf, slot.linearImpulse[ax], useBias);
                } else if (linErr > lin.upperLimit) {
                    solveLinear1D(bodies, iA, iB, rA, rB, wAxis, linErr - lin.upperLimit, 0.0f, h, -kInf, 0.0f, slot.linearImpulse[ax], useBias);
                }
            }
            if (lin.enableMotor && lin.motion != AxisMotion::Locked) {
                const float maxImp = lin.maxMotorForceOrTorque * h;
                float mImp = 0.0f;
                solveLinear1D(bodies, iA, iB, rA, rB, wAxis, 0.0f, lin.motorTargetVelocity, h, -maxImp, maxImp, mImp, false);
            }

            const auto& ang = slot.desc.angularAxes[ax];
            if (ang.motion == AxisMotion::Locked) {
                solveAngular1D(bodies, iA, iB, wAxis, angErrLocal[ax], 0.0f, h, -kInf, kInf, slot.angularImpulse[ax], useBias);
            } else if (ang.motion == AxisMotion::Limited) {
                if (angErrLocal[ax] < ang.lowerLimit) {
                    solveAngular1D(bodies, iA, iB, wAxis, angErrLocal[ax] - ang.lowerLimit, 0.0f, h, 0.0f, kInf, slot.angularImpulse[ax], useBias);
                } else if (angErrLocal[ax] > ang.upperLimit) {
                    solveAngular1D(bodies, iA, iB, wAxis, angErrLocal[ax] - ang.upperLimit, 0.0f, h, -kInf, 0.0f, slot.angularImpulse[ax], useBias);
                }
            }
            if (ang.enableMotor && ang.motion != AxisMotion::Locked) {
                const float maxImp = ang.maxMotorForceOrTorque * h;
                float mImp = 0.0f;
                solveAngular1D(bodies, iA, iB, wAxis, 0.0f, ang.motorTargetVelocity, h, -maxImp, maxImp, mImp, false);
            }
        }
        break;
    }
    }

    // Evaluate breakForce / breakTorque deterministically (only during main biased velocity phase)
    if (useBias && h > math::kSmallEpsilon) {
        slot.lastForce = slot.linearImpulse.length() / h;
        slot.lastTorque = slot.angularImpulse.length() / h;
        if ((slot.desc.breakForce > 0.0f && slot.lastForce > slot.desc.breakForce)
            || (slot.desc.breakTorque > 0.0f && slot.lastTorque > slot.desc.breakTorque)) {
            slot.broken = true;
        }
    }
}

} // namespace cyphys
