#pragma once

#include "cyphys/constraints/Constraint.h"
#include "cyphys/dynamics/BodyStorage.h"
#include "cyphys/dynamics/IslandBuilder.h"
#include "cyphys/dynamics/Solver.h"

#include <cstdint>
#include <vector>

namespace cyphys {

class PhysicsWorld;

/// Manages all rigid-body joints and integrates directly with PhysicsWorld's TGS Soft solver.
class JointManager {
public:
    explicit JointManager(PhysicsWorld& world);

    [[nodiscard]] ConstraintId createJoint(const JointDesc& desc);
    bool destroyJoint(ConstraintId id);
    [[nodiscard]] bool isValid(ConstraintId id) const noexcept;
    [[nodiscard]] bool isBroken(ConstraintId id) const noexcept;

    [[nodiscard]] float lastLinearForce(ConstraintId id) const noexcept;
    [[nodiscard]] float lastAngularTorque(ConstraintId id) const noexcept;

    void setMotorTargetVelocity(ConstraintId id, float targetVel);
    void setAngularDriveTarget(ConstraintId id, const Quat& targetRelRot);
    void setAngularDriveEnabled(ConstraintId id, bool enabled);

    [[nodiscard]] size_t activeJointCount() const noexcept { return activeCount_; }

private:
    struct JointSlot {
        JointDesc desc{};
        uint32_t generation = 1;
        bool alive = false;
        bool broken = false;

        // Cached per-substep impulses for warm-starting & break evaluation
        Vec3 linearImpulse = Vec3::zero();
        Vec3 angularImpulse = Vec3::zero();
        float distImpulse = 0.0f;
        float motorImpulse = 0.0f;
        float limitImpulse = 0.0f;
        float lastForce = 0.0f;
        float lastTorque = 0.0f;
    };

    void collectBodyPairs(std::vector<std::pair<uint32_t, uint32_t>>& outPairs);
    void prepareIsland(const Island& island, float h, bool warmStart);
    void solveIslandVelocity(const Island& island, float h, bool useBias);

    void solveSingleJoint(JointSlot& slot, const IslandFrame& frame, float h, bool useBias);

    PhysicsWorld& world_;
    std::vector<JointSlot> slots_;
    std::vector<uint32_t> freeSlots_;
    std::vector<uint32_t> activePairToSlot_;
    size_t activeCount_ = 0;
};

} // namespace cyphys
