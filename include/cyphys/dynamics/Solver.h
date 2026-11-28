#pragma once

#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/core/JobSystem.h"
#include "cyphys/dynamics/BodyStorage.h"
#include "cyphys/dynamics/IslandBuilder.h"

#include <cstdint>
#include <functional>
#include <memory>
#include <unordered_map>
#include <vector>

namespace cyphys {

struct SolverSettings {
    uint32_t substeps = 4;
    uint32_t velocityIterations = 6;
    uint32_t relaxationIterations = 1;
    /// Soft constraint contact frequency (Hz), à la Box2D v3 / TGS Soft.
    float contactHertz = 30.0f;
    /// Contact damping ratio (1.0 = critically damped, no bounce oscillation).
    float contactDampingRatio = 1.0f;
    float maxPushOutVelocity = 4.0f;
    float allowedPenetration = 0.002f;
    float speculativeDistance = 0.02f;
    float sleepLinearThreshold = 0.04f;
    float sleepAngularThreshold = 0.04f;
    float sleepTimeThreshold = 0.5f;
    bool warmStarting = true;
};

/// Optional callback invoked during each TGS substep for joint/constraint velocity resolution.
struct SubstepConstraintHooks {
    std::function<void(const Island&, float substepDt, bool warmStart)> prepare;
    std::function<void(const Island&, float substepDt, bool useBias)> solveVelocity;
};

struct CachedImpulse {
    float normalImpulse = 0.0f;
    float tangentImpulse1 = 0.0f;
    float tangentImpulse2 = 0.0f;
    uint64_t lastStep = 0;
};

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
        const Vec3& gravity,
        float dt,
        uint64_t stepIndex,
        const SolverSettings& settings,
        IJobSystem& jobSystem,
        const SubstepConstraintHooks* constraintHooks = nullptr);

    void clearWarmStartCache();

private:
    struct WarmSlot {
        uint64_t bodyA = 0;
        uint64_t bodyB = 0;
        uint32_t featureId = 0;
        uint8_t state = 0; // 0=empty, 1=occupied, 2=tombstone
        float normalImpulse = 0.0f;
        float tangentImpulse1 = 0.0f;
        float tangentImpulse2 = 0.0f;
        uint64_t lastStep = 0;
    };

    [[nodiscard]] static size_t hashWarmKey(uint64_t bodyA, uint64_t bodyB, uint32_t featureId) noexcept {
        const uint64_t h = bodyA ^ (bodyB * 0x9E3779B97F4A7C15ull) ^ (static_cast<uint64_t>(featureId) * 0xBF58476D1CE4E5B9ull);
        return static_cast<size_t>(h ^ (h >> 32));
    }

    [[nodiscard]] WarmSlot* findWarmSlot(uint64_t bodyA, uint64_t bodyB, uint32_t featureId) noexcept;
    void upsertWarmSlot(uint64_t bodyA, uint64_t bodyB, uint32_t featureId,
                        float nImp, float t1Imp, float t2Imp, uint64_t stepIndex) noexcept;

    void solveSingleIsland(
        BodyStorage& bodies,
        std::vector<ContactManifold>& manifolds,
        const Island& island,
        const Vec3& gravity,
        float dt,
        const SolverSettings& settings,
        const SubstepConstraintHooks* constraintHooks,
        size_t workerIdx);

    std::vector<WarmSlot> warmTable_;
    struct WorkerScratch;
    std::vector<std::unique_ptr<WorkerScratch>> workerScratches_;
};

} // namespace cyphys
