#pragma once

#include "cyphys/core/Units.h"
#include "cyphys/collision/BroadPhase.h"
#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/collision/SceneQueries.h"
#include "cyphys/core/Cpu.h"
#include "cyphys/core/FrameAllocator.h"
#include "cyphys/core/JobSystem.h"
#include "cyphys/debug/DebugRenderer.h"
#include "cyphys/dynamics/Body.h"
#include "cyphys/dynamics/BodyStorage.h"
#include "cyphys/dynamics/Ccd.h"
#include "cyphys/dynamics/ContactListener.h"
#include "cyphys/dynamics/IslandBuilder.h"
#include "cyphys/dynamics/Solver.h"

#include <cstdint>
#include <memory>
#include <unordered_set>
#include <vector>

namespace cyphys {

struct PhysicsWorldConfig {
    /// cm/s^2, along -Z (up is +Z).
    cyskalyr::Vec3 gravity{0.0f, 0.0f, -kStandardGravity};
    SolverSettings solver{};
    /// Optional externally-owned job system. If nullptr, an internal WorkStealingJobSystem is created.
    IJobSystem* jobSystem = nullptr;
    /// Worker count for internal WorkStealingJobSystem (0 = hardware_concurrency).
    size_t workerThreads = 0;
    CpuBackend simdBackend = CpuBackend::automatic;
    size_t frameAllocatorBytes = 8 * 1024 * 1024;
    size_t initialBodyCapacity = 512;
};

class PhysicsWorld {
public:
    explicit PhysicsWorld(const PhysicsWorldConfig& config = {});
    ~PhysicsWorld();

    PhysicsWorld(const PhysicsWorld&) = delete;
    PhysicsWorld& operator=(const PhysicsWorld&) = delete;

    [[nodiscard]] BodyId createBody(const BodyDesc& desc);
    bool destroyBody(BodyId id);
    [[nodiscard]] bool isBodyValid(BodyId id) const noexcept;

    [[nodiscard]] cyskalyr::WorldRigidTransform getBodyTransform(BodyId id) const noexcept;
    void setBodyTransform(BodyId id, const cyskalyr::WorldRigidTransform& tf);

    [[nodiscard]] cyskalyr::Vec3 getBodyLinearVelocity(BodyId id) const noexcept;
    [[nodiscard]] cyskalyr::Vec3 getBodyAngularVelocity(BodyId id) const noexcept;
    void setBodyLinearVelocity(BodyId id, const cyskalyr::Vec3& v);
    void setBodyAngularVelocity(BodyId id, const cyskalyr::Vec3& w);

    void applyForce(BodyId id, const cyskalyr::Vec3& force);
    void applyTorque(BodyId id, const cyskalyr::Vec3& torque);
    void applyImpulse(BodyId id, const cyskalyr::Vec3& impulse);
    void applyImpulseAtPoint(BodyId id, const cyskalyr::Vec3& impulse, const cyskalyr::DVec3& worldPoint);

    [[nodiscard]] bool isBodySleeping(BodyId id) const noexcept;
    void wakeBody(BodyId id);

    /// Transitions a body between Static, Kinematic, and Dynamic (recomputing mass/inertia and broad-phase layer).
    void setBodyMotionType(BodyId id, MotionType newType, float massOverride = 0.0f);

    /// Refreshes broad-phase and scene-query bounds after in-place deformable shape mutation (e.g. BVH refit).
    void notifyShapeBoundsChanged(BodyId id);

    void setGravity(const cyskalyr::Vec3& g) noexcept { gravity_ = g; }
    [[nodiscard]] const cyskalyr::Vec3& gravity() const noexcept { return gravity_; }

    void setContactListener(IContactListener* listener) noexcept { contactListener_ = listener; }

    /// Disables contact generation between two bodies (reference-counted; used by joints with
    /// collideConnected == false and by ragdolls). Each add must be paired with a remove.
    void addCollisionExclusion(BodyId a, BodyId b);
    void removeCollisionExclusion(BodyId a, BodyId b);
    [[nodiscard]] bool isCollisionExcluded(BodyId a, BodyId b) const noexcept;

    /// Advances the entire physics world by dt seconds (strictly deterministic, zero steady-state heap allocs).
    void step(float dt);

    /// Computes a strict 64-bit deterministic hash of all active body positions, rotations, velocities, and sleep states.
    [[nodiscard]] uint64_t stateHash64() const noexcept;

    /// Lock-free transform snapshot for Cyveyl rendering thread.
    [[nodiscard]] ReadSnapshotView readSnapshot() const noexcept { return bodies_.readSnapshot(); }

    [[nodiscard]] const SceneQueries& queries() const noexcept { return queries_; }

    /// Rebuilds the broad-phase trees of static bodies now (step() also does it once a tree changed by
    /// one leaf in eight since its last rebuild). Worth calling after loading a level, before ray casts:
    /// incremental insertion shapes a tree by insertion order. Results do not change, only query speed.
    void optimizeBroadPhase();

    [[nodiscard]] BodyStorage& bodies() noexcept { return bodies_; }
    [[nodiscard]] const BodyStorage& bodies() const noexcept { return bodies_; }
    [[nodiscard]] uint64_t stepCount() const noexcept { return stepCount_; }

    /// Optional hook used by Jalon 3+ (Joints / CCD / SoftBody) to plug cleanly into step().
    void setConstraintHooks(
        std::function<void(std::vector<std::pair<uint32_t, uint32_t>>&)> collectPairs,
        SubstepConstraintHooks hooks);

    void setPreStepHook(std::function<void(float)> hook) { preStepHook_ = std::move(hook); }
    void setPostStepHook(std::function<void(float)> hook) { postStepHook_ = std::move(hook); }

    void debugDraw(IDebugRenderer& renderer) const;

private:
    /// Caller must hold queries_.lockForWrite().
    void syncBodyToBroadPhase(uint32_t idx, const cyskalyr::DVec3& predictedDisplacement = cyskalyr::DVec3::zero(),
                              bool shapesUnchanged = false);
    /// The two halves of syncBodyToBroadPhase: they touch disjoint trees, so they may run on two threads.
    void syncBodyToPairTree(uint32_t idx, const cyskalyr::DVec3& predictedDisplacement, bool enlargeOnly = false);
    void syncBodyToQueries(uint32_t idx, bool shapesUnchanged, bool enlargeOnly = false,
                           const cyskalyr::DVec3& predictedDisplacement = cyskalyr::DVec3::zero());
    [[nodiscard]] cyskalyr::Aabb bodyLocalBounds(uint32_t idx) const noexcept;
    [[nodiscard]] bool isPairExcluded(uint32_t idxA, uint32_t idxB) const noexcept;
    void dispatchContactEvents();

    cyskalyr::Vec3 gravity_{0.0f, 0.0f, -kStandardGravity};
    SolverSettings solverSettings_{};
    CpuBackend simdBackend_ = CpuBackend::automatic;

    std::unique_ptr<WorkStealingJobSystem> ownedJobSystem_;
    IJobSystem* jobSystem_ = nullptr;

    FrameAllocator frameAllocator_;
    BodyStorage bodies_;
    MultiLayerBroadPhase broadPhase_;
    SceneQueries queries_;
    IslandBuilder islandBuilder_;
    TgsSoftSolver solver_;
    CcdSystem ccd_;
    CcdSettings ccdSettings_{};
    IContactListener* contactListener_ = nullptr;

    // Preallocated scratch buffers reused every step (steady-state zero allocation)
    std::vector<BroadPhasePair> broadPhasePairs_;
    /// Narrow-phase output per fixed-size pair chunk (chunk layout is independent of the worker
    /// count, so concatenating chunks in order is deterministic for any thread count).
    static constexpr size_t kNarrowPhaseGrain = 16;
    std::vector<std::vector<ContactManifold>> chunkManifolds_;
    std::vector<ContactManifold> manifolds_;
    std::vector<uint8_t> broadPhaseActive_; // last active flag pushed to broadPhase_ per slot
    /// Post-solve sync: per slot, what the serial pass still has to do (kSync* bits).
    std::vector<uint8_t> syncFlags_;
    static constexpr uint8_t kSyncAwake = 1;
    static constexpr uint8_t kSyncBroadPhase = 2;
    static constexpr uint8_t kSyncQueryTree = 4;
    static constexpr uint8_t kSyncQueryEntry = 8;
    std::vector<Island> islands_;
    std::vector<std::pair<uint32_t, uint32_t>> constraintPairs_;

    struct ContactPairKey {
        uint64_t lo = 0;
        uint64_t hi = 0;
        BodyId a = BodyId::invalid();
        BodyId b = BodyId::invalid();
        [[nodiscard]] bool operator<(const ContactPairKey& o) const noexcept {
            return lo != o.lo ? lo < o.lo : hi < o.hi;
        }
        [[nodiscard]] bool operator==(const ContactPairKey& o) const noexcept { return lo == o.lo && hi == o.hi; }
    };
    std::vector<ContactPairKey> prevContactPairKeys_;
    std::vector<ContactPairKey> curContactPairKeys_;

    struct CollisionExclusion {
        uint64_t lo = 0;
        uint64_t hi = 0;
        uint32_t refCount = 0;
    };
    std::vector<CollisionExclusion> collisionExclusions_; // sorted by (lo, hi)

    std::function<void(std::vector<std::pair<uint32_t, uint32_t>>&)> collectConstraintPairs_;
    SubstepConstraintHooks constraintHooks_{};
    bool hasConstraintHooks_ = false;
    std::function<void(float)> preStepHook_;
    std::function<void(float)> postStepHook_;

    uint64_t stepCount_ = 0;
};

} // namespace cyphys
