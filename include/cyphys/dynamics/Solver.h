#pragma once

#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/core/JobSystem.h"
#include "cyphys/dynamics/BodyStorage.h"
#include "cyphys/dynamics/InertiaTensor.h"
#include "cyphys/dynamics/IslandBuilder.h"

#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

namespace cyphys {

struct SolverSettings {
    uint32_t substeps = 4;
    /// Per substep (Box2D v3 soft step). More iterations bought no measurable stacking, joint or penetration
    /// quality in docs/PerformanceVsJolt.md and cost about a third of the frame per extra iteration.
    uint32_t velocityIterations = 1;
    uint32_t relaxationIterations = 1;
    /// Soft constraint contact frequency (Hz), à la Box2D v3 / TGS Soft. Clamped to a quarter of the substep rate.
    float contactHertz = 30.0f;
    /// Contact damping ratio (1.0 = critically damped, no bounce oscillation).
    float contactDampingRatio = 1.0f;
    float maxPushOutVelocity = 400.0f; // cm/s
    /// Penetration slop (cm): penetration below this depth is not pushed out (reduces jitter on resting contacts).
    float allowedPenetration = 0.02f; // cm (0.2 let a 16-layer stack settle 3 cm: docs/PerformanceVsJolt.md)
    float speculativeDistance = 2.0f; // cm
    float sleepLinearThreshold = 4.0f; // cm/s
    float sleepAngularThreshold = 0.04f; // rad/s
    float sleepTimeThreshold = 0.5f;
    bool warmStarting = true;
    /// Islands with at least this many constraints (contact manifolds plus joints) are solved with graph
    /// colouring: the constraints of one colour touch disjoint bodies, so contacts are solved four at a time with
    /// SIMD and, for an island too large to share the threads with the others, everything of a colour runs in
    /// parallel (src/dynamics/SolverLargeIsland.cpp). Smaller islands are solved sequentially, one per thread.
    /// The choice never depends on the thread count, so results stay identical for any thread count; changing
    /// it changes the results (the colour order is not the sequential order). 0 solves every island
    /// sequentially.
    uint32_t parallelIslandMinConstraints = 128;
};

/// Soft constraint coefficients (Box2D v3 "soft step"): bias = biasRate * C, impulse is scaled by massScale and
/// relaxed by impulseScale * accumulatedImpulse.
struct Softness {
    float biasRate = 0.0f;
    float massScale = 1.0f;
    float impulseScale = 0.0f;
};

/// hertz <= 0 yields a rigid constraint without position bias.
[[nodiscard]] inline Softness makeSoftness(float hertz, float dampingRatio, float h) noexcept {
    if (hertz <= 0.0f || h <= 0.0f) {
        return Softness{0.0f, 1.0f, 0.0f};
    }
    const float omega = cyskalyr::kTwoPi * hertz;
    const float a1 = 2.0f * dampingRatio + h * omega;
    const float a2 = h * omega * a1;
    const float a3 = 1.0f / (1.0f + a2);
    return Softness{omega / a1, a2 * a3, a3};
}

/// Per-step solver state of one body that every constraint sweep reads and writes (gathered from BodyStorage once
/// per step, scattered back at the end): the velocities of the center of mass, the inverse mass and the world
/// inverse inertia, frozen for the whole step, on one cache line. What only the integrations and the position
/// updates touch is in SolverBodyMotion, at the same index of a second array.
struct alignas(64) SolverBody {
    cyskalyr::Vec3 v = cyskalyr::Vec3::zero();
    float invMass = 0.0f;
    cyskalyr::Vec3 w = cyskalyr::Vec3::zero();
    float linearDampingFactor = 1.0f;
    SymMat3 invI = SymMat3::zero();
    float angularDampingFactor = 1.0f;
    float reserved = 0.0f;
};
static_assert(sizeof(SolverBody) == 64, "a solver body is one cache line");

/// The rest of the solver state of a body: dp / dq are the COM displacement and rotation accumulated since the
/// beginning of the step.
struct SolverBodyMotion {
    cyskalyr::Vec3 dp = cyskalyr::Vec3::zero();
    /// Accumulated rotation vector sum(w * h) since the start of the step (linearised contact separation update:
    /// exact for rolling round shapes, whose contact point is not a material point).
    cyskalyr::Vec3 dtheta = cyskalyr::Vec3::zero();
    /// Per-substep velocity increments from gravity and external forces / torques.
    cyskalyr::Vec3 dv = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 dw = cyskalyr::Vec3::zero();
    cyskalyr::Quat dq = cyskalyr::Quat::identity();
};

/// Per-island context handed to constraint hooks (joints). `bodies[k]` and `motions[k]` are the solver state of
/// island.bodyIndices[k]; `bodyToLocal[slot]` maps a body slot to k for every dynamic body of this island
/// (undefined for other slots).
struct IslandSolveContext {
    const Island* island = nullptr;
    BodyStorage* storage = nullptr;
    SolverBody* bodies = nullptr;
    SolverBodyMotion* motions = nullptr;
    const uint32_t* bodyToLocal = nullptr;
    const SolverSettings* settings = nullptr;
    float dt = 0.0f;
    float h = 0.0f;
    float invH = 0.0f;
    uint32_t substeps = 1;
    bool warmStarting = true;
};

/// Constraint callbacks invoked by the TGS Soft island solve. Calls for one island come in the order below; in a
/// large island (SolverSettings::parallelIslandMinConstraints) successive calls may run on different threads, so
/// hooks must not keep per-thread state.
struct SubstepConstraintHooks {
    /// Once per step, after the island bodies were gathered (cache anchors, effective masses, scale warm start).
    std::function<void(const IslandSolveContext&)> prepare;
    /// Each substep after velocity integration: refresh pose dependent data and apply the accumulated impulses.
    std::function<void(const IslandSolveContext&)> warmStart;
    /// Each velocity (useBias = true) and relaxation (useBias = false) iteration.
    std::function<void(const IslandSolveContext&, bool useBias)> solveVelocity;
    /// Each substep after position integration (refresh pose dependent data for the relaxation iterations).
    std::function<void(const IslandSolveContext&)> positionsUpdated;
    /// Once per step after the last substep (store impulses, evaluate break thresholds).
    std::function<void(const IslandSolveContext&)> finalize;

    /// Optional: the same five calls for part of the island's constraints (`count` values of
    /// Island::constraintIndices). When all five are set, a large island colours its constraints together with
    /// its contacts and calls these per block: blocks of one stage may run at the same time on different threads
    /// and touch disjoint dynamic bodies, each constraint is in exactly one block of each stage, and the stages
    /// come in the order of the calls above. Without them, a large island calls the island hooks one at a time.
    using SubsetHook = std::function<void(const IslandSolveContext&, const uint32_t* constraints, uint32_t count)>;
    SubsetHook prepareSubset;
    SubsetHook warmStartSubset;
    std::function<void(const IslandSolveContext&, const uint32_t* constraints, uint32_t count, bool useBias)> solveVelocitySubset;
    SubsetHook positionsUpdatedSubset;
    SubsetHook finalizeSubset;

    [[nodiscard]] bool subsetsSupported() const noexcept {
        return prepareSubset && warmStartSubset && solveVelocitySubset && positionsUpdatedSubset && finalizeSubset;
    }
};

class StateReader;
class StateWriter;

/// TGS Soft (Temporal Gauss-Seidel with Substepping & Soft Constraints) rigid body solver.
class TgsSoftSolver {
public:
    TgsSoftSolver();
    ~TgsSoftSolver();

    void solveIslands(
        BodyStorage& bodies,
        std::vector<ContactManifold>& manifolds,
        const std::vector<Island>& islands,
        size_t activeIslandCount,
        const cyskalyr::Vec3& gravity,
        float dt,
        uint64_t stepIndex,
        const SolverSettings& settings,
        IJobSystem& jobSystem,
        const SubstepConstraintHooks* constraintHooks = nullptr,
        const std::vector<std::pair<uint32_t, uint32_t>>* constraintPairs = nullptr);

    void clearWarmStartCache();

    /// The impulses the next step starts from, for PhysicsWorld::saveState. Reading checks them, or takes them (`apply`,
    /// after a check that went well).
    void saveState(StateWriter& out) const;
    bool readState(StateReader& in, bool apply);

    /// Number of contact points currently cached for warm starting (diagnostics / tests).
    [[nodiscard]] size_t warmStartEntryCount() const noexcept { return warm_.pointCount; }
    /// Number of contact points the cache holds without allocating.
    [[nodiscard]] size_t warmStartCapacity() const noexcept { return warm_.points.size(); }

    struct ContactConstraint;
    struct LargeIslandState;

private:
    // Warm-start cache: the impulses of the contact points of the last steps, kept per body pair. Pairs are
    // sorted by (bodyA, bodyB) and the points of a pair by feature id, so a step reads and writes the cache in
    // the order of its manifolds (the broad phase sorts the pairs the same way) instead of hashing every point.
    struct WarmPair {
        uint64_t bodyA = 0;
        uint64_t bodyB = 0;
        uint32_t begin = 0; // first point
        uint32_t count = 0;

        static constexpr bool kPlainState = true;
    };
    struct WarmPoint {
        uint64_t lastStep = 0;
        uint32_t featureId = 0;
        float normalImpulse = 0.0f;
        float tangentImpulse1 = 0.0f;
        float tangentImpulse2 = 0.0f;
        /// Substep length the impulses were computed with (impulses are rescaled when it changes).
        float substepDt = 0.0f;
        uint32_t unused = 0; // no padding: see SavedState

        static constexpr bool kPlainState = true;
    };
    struct WarmStore {
        std::vector<WarmPair> pairs;
        std::vector<WarmPoint> points;
        size_t pairCount = 0;
        size_t pointCount = 0;
    };
    /// A slice of the manifold list and the cached pairs with the same keys, merged by one task.
    struct WarmChunk {
        uint32_t seqBegin = 0, seqEnd = 0; // manifolds
        uint32_t oldBegin = 0, oldEnd = 0; // pairs of the cache
        uint32_t pairOffset = 0, pointOffset = 0; // where the chunk writes
        uint32_t pairsOut = 0, pointsOut = 0;
        uint32_t pairFinal = 0, pointFinal = 0; // where its output ends up
    };

    void warmLookup(std::vector<ContactManifold>& manifolds, float h, uint64_t stepIndex, IJobSystem& jobSystem);
    void warmWriteBack(const std::vector<ContactManifold>& manifolds, uint64_t stepIndex, IJobSystem& jobSystem);
    [[nodiscard]] bool warmMergeChunk(ContactManifold* manifolds, const uint32_t* order, WarmChunk& chunk,
                                      WarmPair* outPairs, WarmPoint* outPoints, float h, uint64_t stepIndex) noexcept;

    void solveSingleIsland(
        BodyStorage& bodies,
        std::vector<ContactManifold>& manifolds,
        const Island& island,
        size_t islandIndex,
        const cyskalyr::Vec3& gravity,
        float dt,
        const SolverSettings& settings,
        const SubstepConstraintHooks* constraintHooks);

    void solveLargeIsland(
        BodyStorage& bodies,
        std::vector<ContactManifold>& manifolds,
        const Island& island,
        size_t islandIndex,
        const cyskalyr::Vec3& gravity,
        float dt,
        const SolverSettings& settings,
        const SubstepConstraintHooks* constraintHooks,
        const std::vector<std::pair<uint32_t, uint32_t>>* constraintPairs,
        LargeIslandState& state,
        IJobSystem* jobSystem);

    WarmStore warm_;
    /// The cache of the step being prepared, then the previous one.
    WarmStore warmNext_;
    /// Output of the chunks before they are packed (several tasks only).
    WarmStore warmStage_;
    std::vector<WarmChunk> warmChunks_;
    /// Cache point of manifold point (4 * manifoldIndex + point), or kInvalidIndex.
    std::vector<uint32_t> warmRefs_;
    /// Sort keys of the points of one pair: 4 per manifold.
    std::vector<uint64_t> warmSort_;
    /// Manifolds sorted by pair, only for a manifold list that is not.
    std::vector<uint32_t> warmOrder_;

    // Per-step scratch shared by all islands; each island owns a disjoint range (no worker-index ownership).
    std::vector<SolverBody> solverBodies_;
    std::vector<SolverBodyMotion> solverMotions_;
    std::vector<ContactConstraint> contactConstraints_;
    std::vector<uint32_t> bodyToLocal_;
    std::vector<size_t> islandBodyOffset_;
    std::vector<size_t> islandContactOffset_;
    /// One scratch per coloured island of the step (in island order), so they can be solved concurrently.
    std::vector<std::unique_ptr<LargeIslandState>> large_;
    /// Per active island: 0 = sequential solve, 1 = coloured on one thread, 2 = coloured with every worker.
    std::vector<uint8_t> islandMode_;
    std::vector<uint32_t> islandLargeSlot_;
};

} // namespace cyphys
