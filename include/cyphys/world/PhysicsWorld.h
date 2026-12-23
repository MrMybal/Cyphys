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
#include "cyphys/world/SavedState.h"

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
    /// A body made dynamic weighs `massOverride` when it is > 0, or else what was last given to it (this argument or
    /// BodyDesc::massOverride), or else what its density says.
    void setBodyMotionType(BodyId id, MotionType newType, float massOverride = 0.0f);

    /// Refreshes broad-phase and scene-query bounds after in-place deformable shape mutation (e.g. BVH refit).
    void notifyShapeBoundsChanged(BodyId id);

    /// Wakes the sleeping bodies once the gravity is more than 5 % away from the one they fell asleep under, so
    /// that a gravity set at every step, about the same, lets them sleep.
    void setGravity(const cyskalyr::Vec3& g);
    [[nodiscard]] const cyskalyr::Vec3& gravity() const noexcept { return gravity_; }

    /// Null for none. A listener may call it from its own callbacks: the one set then receives the rest of the events
    /// of the step.
    void setContactListener(IContactListener* listener) noexcept { contactListener_ = listener; }

    /// Disables contact generation between two bodies (reference-counted; used by joints with
    /// collideConnected == false and by ragdolls). Each add must be paired with a remove.
    void addCollisionExclusion(BodyId a, BodyId b);
    void removeCollisionExclusion(BodyId a, BodyId b);
    [[nodiscard]] bool isCollisionExcluded(BodyId a, BodyId b) const noexcept;

    /// Advances the entire physics world by dt seconds (strictly deterministic, zero steady-state heap allocs).
    void step(float dt);

    /// Writes everything the next steps depend on (see SavedState). Not during a step.
    void saveState(StateWriter& out) const;
    /// Comes back to a saved state, in this world or in one made with the same configuration: the next steps give what
    /// they gave, to the last bit, and the bodies have the same ids. The cost goes with the bodies that changed.
    ///
    /// What owns bodies or joints and was made since the state was saved (Ragdoll, SkeletalPhysicsInstance,
    /// FractureCluster, a JointManager's joints) must be destroyed first: its ids will be given to others. The contacts of
    /// the last step are not in the state: debugDraw shows some again after the next one. A mesh deformed in place
    /// (refit) is not either: give it back its form before restoring the world.
    ///
    /// Fails, and changes nothing, when the state is cut or damaged, or has a position that is not finite.
    [[nodiscard]] Status restoreState(StateReader& in);

    /// Computes a strict 64-bit deterministic hash of all active body positions, rotations, velocities, and sleep states.
    [[nodiscard]] uint64_t stateHash64() const noexcept;

    /// Lock-free transform snapshot for Cyveyl rendering thread.
    [[nodiscard]] ReadSnapshotView readSnapshot() const noexcept { return bodies_.readSnapshot(); }

    [[nodiscard]] const SceneQueries& queries() const noexcept { return queries_; }

    /// Rebuilds the broad-phase trees of static bodies now (step() also does it once a tree changed by
    /// one leaf in eight since its last rebuild). Worth calling after loading a level, before ray casts:
    /// incremental insertion shapes a tree by insertion order. Results do not change, only query speed.
    void optimizeBroadPhase();

    /// Direct access to the body arrays. Writes made through it are not tracked: after a call to this non-const
    /// overload, the next snapshot is written in full instead of being updated for the bodies that changed. To
    /// read, prefer the const overload (std::as_const(world).bodies()). A reference kept across steps must not be
    /// used to move a sleeping, static or kinematic body: setBodyTransform does it, and updates the collision proxies
    /// too.
    [[nodiscard]] BodyStorage& bodies() noexcept {
        snapshotEverything_ = true;
        kinematicRoomKnown_ = false;
        return bodies_;
    }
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
    /// The bounds of a body as the pair search sees them, without the fat margin of its proxy.
    [[nodiscard]] cyskalyr::DAabb bodyWorldBounds(uint32_t idx) const noexcept;
    /// Wakes the sleeping dynamic bodies, other than `idx`, whose bounds meet `box`: something changes there.
    void wakeSleepersNear(uint32_t idx, const cyskalyr::DAabb& box);
    /// Before the contacts of the last step are replaced: the sleeping bodies a kinematic body touched.
    void noteSleepersOnKinematics();
    /// Where the speed of a kinematic body takes it in `dt`.
    [[nodiscard]] cyskalyr::WorldRigidTransform kinematicPoseAfter(uint32_t idx, float dt) const noexcept;
    /// True when a kinematic body can reach in `dt` what is beyond the contact distance.
    [[nodiscard]] bool outrunsContacts(uint32_t idx, float dt) const noexcept;
    /// True when the fat bounds of a kinematic body surely hold where `dt` takes it: its proxy has nothing to learn.
    [[nodiscard]] bool hasRoomAhead(uint32_t idx, float dt) const noexcept;
    /// After the solve: the kinematic bodies go where their speed takes them (`moving`: the slots to look at, or null
    /// for every slot).
    void moveKinematics(float dt, const std::vector<uint32_t>* moving);
    /// Checks a state, or takes it (`apply`, after a check that went well).
    bool readState(StateReader& in, bool apply);
    /// Once the new contacts are known and solved: wakes those that are no longer touched.
    void wakeSleepersLeftBehind();

    cyskalyr::Vec3 gravity_{0.0f, 0.0f, -kStandardGravity};
    cyskalyr::Vec3 gravityAsleep_{0.0f, 0.0f, -kStandardGravity}; // the one the sleeping bodies fell asleep under, or close
    SolverSettings solverSettings_{};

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
    /// First manifold of each narrow-phase chunk in the merged list.
    std::vector<size_t> chunkOffsets_;
    std::vector<ContactManifold> manifolds_;
    /// What the narrow phase reads of a body, in one cache line: a pair then costs one line per body instead of
    /// one per array of BodyStorage. Filled before the narrow phase for the bodies that can move (awake dynamic,
    /// kinematic); the others are read from BodyStorage when a pair needs them.
    struct NarrowBody {
        double posX = 0.0, posY = 0.0, posZ = 0.0;
        cyskalyr::Quat rotation = cyskalyr::Quat::identity();
        const Shape* shape = nullptr;
        CollisionMask blockMask = 0;
        CollisionMask overlapMask = 0;
        uint32_t generation = 0; // 0: no body in this slot
        MotionType motionType = MotionType::Static;
        CollisionChannel channel = CollisionChannel::WorldDynamic;
        uint8_t sleeping = 0;
        uint8_t isTrigger = 0;
    };
    void loadNarrowBody(NarrowBody& out, uint32_t idx) const noexcept;
    /// For a pair that does not touch at the beginning of the step: the contacts with a kinematic body (`moved`) where
    /// the step takes it, with the gap there is before. Without them, a fast door would sink into what it hits for a
    /// step. False when there are none.
    bool collideOnArrival(const NarrowBody& bA, const NarrowBody& bB, uint32_t moved, bool movedIsA, float dt,
                          std::vector<ContactManifold>& out) const;
    std::vector<NarrowBody> narrowBodies_;
    std::vector<uint8_t> narrowFresh_; // 1: narrowBodies_[slot] was filled this step
    bool narrowFreshEverySlot_ = false; // narrowFresh_ was last written for every slot (else: all 0 between steps)
    std::vector<uint8_t> broadPhaseActive_; // last active flag pushed to broadPhase_ per slot
    /// Slots of the bodies that can move (BodyStorage::collectMoving), before the solve and after it. In a
    /// world mostly asleep (at most one body in kSparseWorldRatio can move), the loops of a step go through
    /// them instead of every slot, so a sleeping body costs a step next to nothing.
    static constexpr size_t kSparseWorldRatio = 4;
    bool previousStepSparse_ = false;
    std::vector<uint32_t> movingBefore_;
    std::vector<uint32_t> movingAfter_;
    std::vector<uint32_t> movingAfterPrevious_; // movingAfter_ of the step before
    std::vector<uint32_t> ccdWoken_;            // sleeping bodies a CCD impact woke this step
    std::vector<uint32_t> fellAsleep_;          // bodies the solve of this step moved, then put to sleep
    std::vector<uint32_t> activeOutdated_;      // dynamic bodies whose broadPhaseActive_ flag is out of date
    /// Slots changed through the API since the last snapshot; when snapshotEverything_ is set, no list is kept
    /// and the next snapshot is written in full.
    std::vector<uint32_t> snapshotChanged_;
    bool snapshotEverything_ = true;
    void noteBodyChanged(uint32_t idx);
    /// Post-solve sync: per body of movingAfter_ (per slot when the lists are not used), what the serial pass
    /// still has to do (kSync* bits).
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
    std::vector<ContactPairKey> heldSleepers_; // a: the kinematic body, b: the sleeping one it touched
    std::vector<ContactPairKey> stillHeld_;    // of which, those this step's contacts still hold
    bool kinematicDestroyed_ = false;          // since the last step
    /// What the fat bounds of a kinematic body have beyond the bounds of where it stands, on each side, cm. Noted
    /// whenever its proxy is brought up to date; zero says nothing. No result depends on it: it only saves working
    /// out bounds that the proxy already holds.
    struct KinematicRoom {
        cyskalyr::Vec3 below = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 above = cyskalyr::Vec3::zero();
    };
    std::vector<KinematicRoom> kinematicRoom_; // by body slot
    bool kinematicRoomKnown_ = false;          // false once the body arrays may have been written directly
    /// A kinematic body that leaves its fat bounds in the step to come, and the bounds of its whole way.
    struct KinematicWay {
        uint32_t slot = 0;
        cyskalyr::DAabb bounds;
    };
    std::vector<KinematicWay> kinematicWays_; // scratch of step()
    std::vector<BroadPhasePair> restoredTouches_; // after restoreState, in place of the contacts of the last step
    BodyStorage::StateChanges stateChanges_;      // scratch of restoreState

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
