#pragma once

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
    Vec3 gravity{0.0f, -9.81f, 0.0f};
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

    [[nodiscard]] WorldTransform getBodyTransform(BodyId id) const noexcept;
    void setBodyTransform(BodyId id, const WorldTransform& tf);

    [[nodiscard]] Vec3 getBodyLinearVelocity(BodyId id) const noexcept;
    [[nodiscard]] Vec3 getBodyAngularVelocity(BodyId id) const noexcept;
    void setBodyLinearVelocity(BodyId id, const Vec3& v);
    void setBodyAngularVelocity(BodyId id, const Vec3& w);

    void applyForce(BodyId id, const Vec3& force);
    void applyTorque(BodyId id, const Vec3& torque);
    void applyImpulse(BodyId id, const Vec3& impulse);
    void applyImpulseAtPoint(BodyId id, const Vec3& impulse, const WorldPos& worldPoint);

    [[nodiscard]] bool isBodySleeping(BodyId id) const noexcept;
    void wakeBody(BodyId id);

    void setGravity(const Vec3& g) noexcept { gravity_ = g; }
    [[nodiscard]] const Vec3& gravity() const noexcept { return gravity_; }

    void setContactListener(IContactListener* listener) noexcept { contactListener_ = listener; }

    /// Advances the entire physics world by dt seconds (strictly deterministic, zero steady-state heap allocs).
    void step(float dt);

    /// Computes a strict 64-bit deterministic hash of all active body positions, rotations, velocities, and sleep states.
    [[nodiscard]] uint64_t stateHash64() const noexcept;

    /// Lock-free transform snapshot for Cyveyl rendering thread.
    [[nodiscard]] ReadSnapshotView readSnapshot() const noexcept { return bodies_.readSnapshot(); }

    [[nodiscard]] const SceneQueries& queries() const noexcept { return queries_; }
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
    void syncBodyToBroadPhase(uint32_t idx);
    void dispatchContactEvents();

    Vec3 gravity_{0.0f, -9.81f, 0.0f};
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
    std::vector<std::vector<ContactManifold>> threadManifolds_;
    std::vector<ContactManifold> manifolds_;
    std::vector<Island> islands_;
    std::vector<std::pair<uint32_t, uint32_t>> constraintPairs_;

    std::vector<uint64_t> prevContactPairKeys_;
    std::vector<uint64_t> curContactPairKeys_;

    std::function<void(std::vector<std::pair<uint32_t, uint32_t>>&)> collectConstraintPairs_;
    SubstepConstraintHooks constraintHooks_{};
    bool hasConstraintHooks_ = false;
    std::function<void(float)> preStepHook_;
    std::function<void(float)> postStepHook_;

    uint64_t stepCount_ = 0;
};

} // namespace cyphys
