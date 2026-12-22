#pragma once

#include "cyphys/constraints/Constraint.h"
#include "cyphys/dynamics/BodyStorage.h"
#include "cyphys/dynamics/IslandBuilder.h"
#include "cyphys/dynamics/Solver.h"

#include <cstdint>
#include <vector>

namespace cyphys {

class PhysicsWorld;
class StateReader;
class StateWriter;
struct Status;

/// Manages all rigid-body joints and integrates directly with PhysicsWorld's TGS Soft solver.
///
/// Joints are soft constraints (Box2D v3 soft step driven by JointDesc::stiffnessHertz / dampingRatio, clamped to a
/// quarter of the substep rate; stiffnessHertz <= 0 selects that maximum stiffness). Accumulated impulses are
/// warm-started across substeps and steps (rescaled when the substep length changes). Limits are speculative
/// inequality rows, motors and drives are clamped per substep (|impulse| <= maxForceOrTorque * h).
/// When JointDesc::collideConnected is false, contacts between the two bodies are disabled for the joint lifetime
/// (until destroyJoint, also while broken).
class JointManager {
public:
    explicit JointManager(PhysicsWorld& world);
    ~JointManager();

    JointManager(const JointManager&) = delete;
    JointManager& operator=(const JointManager&) = delete;

    [[nodiscard]] ConstraintId createJoint(const JointDesc& desc);
    bool destroyJoint(ConstraintId id);
    [[nodiscard]] bool isValid(ConstraintId id) const noexcept;
    [[nodiscard]] bool isBroken(ConstraintId id) const noexcept;

    /// Largest constraint force / torque over the substeps of the last step (kg.cm/s^2, kg.cm^2/s^2); breakForce / breakTorque are
    /// compared against these values.
    [[nodiscard]] float lastLinearForce(ConstraintId id) const noexcept;
    [[nodiscard]] float lastAngularTorque(ConstraintId id) const noexcept;

    void setMotorTargetVelocity(ConstraintId id, float targetVel);
    void setAngularDriveTarget(ConstraintId id, const cyskalyr::Quat& targetRelRot);
    void setAngularDriveEnabled(ConstraintId id, bool enabled);

    [[nodiscard]] size_t activeJointCount() const noexcept { return activeCount_; }

    /// The joints with the impulses their next step starts from: see SavedState. Goes with the state of the world, which
    /// holds the bodies and the collision exclusions. A restore that fails changes nothing.
    void saveState(StateWriter& out) const;
    [[nodiscard]] Status restoreState(StateReader& in);

private:
    enum class RowKind : uint8_t { Equality = 0, Lower = 1, Motor = 2 };

    /// Generic 1D row: Cdot = n·(vB - vA) + jB·wB - jA·wA (angular rows have n = 0, jA = jB = axis).
    struct Row {
        cyskalyr::Vec3 n = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 jA = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 jB = cyskalyr::Vec3::zero();
        float mass = 0.0f;
        float C = 0.0f;
        float impulse = 0.0f;
        float target = 0.0f;
        float maxImpulse = 0.0f;
        RowKind kind = RowKind::Equality;
    };

    // Row slots (stable per joint so accumulated impulses can be warm-started).
    static constexpr uint32_t kRowLin = 0;       // 0..2  linear axis: equality or lower limit
    static constexpr uint32_t kRowLinUpper = 3;  // 3..5  linear upper limit
    static constexpr uint32_t kRowLinMotor = 6;  // 6..8  linear motor
    static constexpr uint32_t kRowAng = 9;       // 9..11 angular axis: equality or lower limit
    static constexpr uint32_t kRowAngUpper = 12; // 12..14 angular upper limit
    static constexpr uint32_t kRowAngMotor = 15; // 15..17 angular motor
    static constexpr uint32_t kRowSwing = 18;    // cone swing limit
    static constexpr uint32_t kRowCount = 19;

    /// Per-joint solver cache, prepared once per step and refreshed once per substep phase. What every stage reads
    /// of every joint comes first (four cache lines: a point joint touches nothing else), then the angular blocks,
    /// the rows and the proxies of static or kinematic sides.
    struct alignas(64) JointCache {
        SolverBody* a = nullptr;
        SolverBody* b = nullptr;
        /// Motions of the two bodies (proxyMotion for a static or kinematic side).
        const SolverBodyMotion* motionA = nullptr;
        const SolverBodyMotion* motionB = nullptr;
        uint32_t rowMask = 0;
        JointType type = JointType::Point;
        uint8_t angBlock = 0;
        bool usePoint = false;
        bool useDrive = false;
        bool prepared = false;
        /// The pose dependent data below match the current poses of the two bodies: set by the refresh that
        /// follows the position integration, so the warm start of the next substep does not compute them again.
        bool poseFresh = false;
        Softness soft{};
        cyskalyr::Vec3 r0A = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 r0B = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 deltaCenter = cyskalyr::Vec3::zero();
        // Pose dependent data (constant during the iterations of a substep phase).
        cyskalyr::Vec3 rA = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 rB = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 d = cyskalyr::Vec3::zero();
        // Point (ball-socket) block.
        cyskalyr::Mat3 pointKinv = cyskalyr::Mat3::zero();
        cyskalyr::Vec3 pointImpulse = cyskalyr::Vec3::zero();
        /// Largest constraint force / torque over the substeps of the current step (break evaluation).
        float maxForce = 0.0f;
        float maxTorque = 0.0f;
        float prevH = 0.0f;
        // Impulses of the angular lock and of the drive (read by the load of every joint).
        cyskalyr::Vec3 angImpulse = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 driveImpulse = cyskalyr::Vec3::zero();
        cyskalyr::Mat3 driveFrame = cyskalyr::Mat3::identity();

        // Angular lock block: 3 = full (Fixed / Slider), 2 = hinge perpendicular axes.
        cyskalyr::Mat3 angKinv = cyskalyr::Mat3::zero();
        cyskalyr::Vec3 angC = cyskalyr::Vec3::zero();
        float hingeK[3] = {0.0f, 0.0f, 0.0f}; // inverse 2x2: [k11 k12; k12 k22]
        cyskalyr::Mat3 frameA = cyskalyr::Mat3::identity();
        cyskalyr::Quat qFA0 = cyskalyr::Quat::identity();
        cyskalyr::Quat qFB0 = cyskalyr::Quat::identity();
        cyskalyr::Mat3 sumInvI = cyskalyr::Mat3::zero();
        // ConeTwist angular drive (spring-damper, implicit soft constraint).
        cyskalyr::Vec3 driveBias = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 driveMass = cyskalyr::Vec3::zero();
        float driveGamma = 0.0f;
        float driveBiasCoeff = 0.0f;
        float driveMaxImpulse = 0.0f;

        Row rows[kRowCount]{};
        SolverBody proxyA{};
        SolverBody proxyB{};
        /// Of the side that is not dynamic, there is one at most: a kinematic body advances with the others.
        SolverBodyMotion proxyMotion{};
    };

    struct JointSlot {
        JointDesc desc{};
        uint32_t generation = 1;
        bool alive = false;
        bool broken = false;
        bool exclusionAdded = false;
        bool orphaned = false; // one of its bodies was destroyed, and the other one told
        cyskalyr::WorldRigidTransform anchorPose = cyskalyr::WorldRigidTransform::identity(); // of its body that is not dynamic, if any
        float lastForce = 0.0f;
        float lastTorque = 0.0f;
    };

    void collectBodyPairs(std::vector<std::pair<uint32_t, uint32_t>>& outPairs);
    void prepareIsland(const IslandSolveContext& ctx);
    void warmStartIsland(const IslandSolveContext& ctx);
    void solveIslandVelocity(const IslandSolveContext& ctx, bool useBias);
    void refreshIsland(const IslandSolveContext& ctx);
    void finalizeIsland(const IslandSolveContext& ctx);
    void prepareSubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count);
    void warmStartSubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count);
    void solveVelocitySubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count, bool useBias);
    void refreshSubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count);
    void finalizeSubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count);

    void prepareJoint(const JointSlot& slot, JointCache& cache, const IslandSolveContext& ctx);
    void refreshJoint(const JointSlot& slot, JointCache& cache) const noexcept;
    static void warmStartJoint(JointCache& cache) noexcept;
    static void accumulateJointLoad(JointCache& cache, float invH) noexcept;
    static void moveJointProxy(JointCache& cache, float h) noexcept;
    static void solveJoint(JointCache& cache, float invH, bool useBias) noexcept;
    void wakeJointBodies(const JointSlot& slot);
    /// Checks the joints of a state, or takes them (`apply`, after a check that went well).
    bool readState(StateReader& in, bool apply);

    PhysicsWorld& world_;
    std::vector<JointSlot> slots_;
    std::vector<JointCache> caches_;
    std::vector<uint32_t> freeSlots_;
    std::vector<uint32_t> activePairToSlot_;
    size_t activeCount_ = 0;
};

} // namespace cyphys
