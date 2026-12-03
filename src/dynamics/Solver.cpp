#include <CyInsightLib/Macros.hpp>
#include "cyphys/dynamics/Solver.h"
#include "dynamics/SolverInternal.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace cyphys {

namespace {

constexpr size_t kInitialWarmCapacity = 16384; // power of two
constexpr uint64_t kWarmEvictionPeriod = 32;
constexpr uint64_t kWarmMaxAge = 4;

using namespace solver_detail;

} // namespace

TgsSoftSolver::TgsSoftSolver()
    : warmTable_(kInitialWarmCapacity), warmScratch_(kInitialWarmCapacity) {}

TgsSoftSolver::~TgsSoftSolver() = default;

void TgsSoftSolver::clearWarmStartCache() {
    std::fill(warmTable_.begin(), warmTable_.end(), WarmSlot{});
    warmOccupied_ = 0;
}

uint32_t TgsSoftSolver::findWarmSlot(uint64_t bodyA, uint64_t bodyB, uint32_t featureId) const noexcept {
    const size_t size = warmTable_.size();
    const size_t mask = size - 1;
    size_t idx = hashWarmKey(bodyA, bodyB, featureId) & mask;
    // Load factor is kept <= 1/2, so an empty slot always terminates the probe sequence.
    for (size_t probe = 0; probe < size; ++probe) {
        const WarmSlot& slot = warmTable_[idx];
        if (slot.state == 0) return kInvalidIndex;
        if (slot.bodyA == bodyA && slot.bodyB == bodyB && slot.featureId == featureId) {
            return static_cast<uint32_t>(idx);
        }
        idx = (idx + 1) & mask;
    }
    return kInvalidIndex;
}

void TgsSoftSolver::insertWarmSlot(std::vector<WarmSlot>& table, const WarmSlot& value) noexcept {
    const size_t size = table.size();
    const size_t mask = size - 1;
    size_t idx = hashWarmKey(value.bodyA, value.bodyB, value.featureId) & mask;
    for (size_t probe = 0; probe < size; ++probe) {
        WarmSlot& slot = table[idx];
        if (slot.state == 0) {
            slot = value;
            slot.state = 1;
            return;
        }
        idx = (idx + 1) & mask;
    }
}

void TgsSoftSolver::upsertWarmSlot(const WarmSlot& value) noexcept {
    const size_t size = warmTable_.size();
    const size_t mask = size - 1;
    size_t idx = hashWarmKey(value.bodyA, value.bodyB, value.featureId) & mask;
    for (size_t probe = 0; probe < size; ++probe) {
        WarmSlot& slot = warmTable_[idx];
        if (slot.state == 0) {
            slot = value;
            slot.state = 1;
            ++warmOccupied_;
            return;
        }
        if (slot.bodyA == value.bodyA && slot.bodyB == value.bodyB && slot.featureId == value.featureId) {
            slot = value;
            slot.state = 1;
            return;
        }
        idx = (idx + 1) & mask;
    }
}

void TgsSoftSolver::rebuildWarmTable(size_t newCapacity, uint64_t stepIndex, bool evictStale) {
    // Rehash into the preallocated scratch table (allocates only when the capacity grows).
    if (warmScratch_.size() != newCapacity) {
        warmScratch_.assign(newCapacity, WarmSlot{});
    } else {
        std::fill(warmScratch_.begin(), warmScratch_.end(), WarmSlot{});
    }
    size_t count = 0;
    for (const WarmSlot& slot : warmTable_) {
        if (slot.state != 1) continue;
        if (evictStale && stepIndex > slot.lastStep + kWarmMaxAge) continue;
        insertWarmSlot(warmScratch_, slot);
        ++count;
    }
    warmTable_.swap(warmScratch_);
    warmOccupied_ = count;
    if (warmScratch_.size() != newCapacity) {
        warmScratch_.assign(newCapacity, WarmSlot{});
    }
}

void TgsSoftSolver::solveIslands(
    BodyStorage& bodies,
    std::vector<ContactManifold>& manifolds,
    const std::vector<Island>& islands,
    size_t activeIslandCount,
    const cyskalyr::Vec3& gravity,
    float dt,
    uint64_t stepIndex,
    const SolverSettings& settings,
    IJobSystem& jobSystem,
    const SubstepConstraintHooks* constraintHooks,
    const std::vector<std::pair<uint32_t, uint32_t>>* constraintPairs) {
    CYI_SCOPE("Cyphys/Solver/islands");
    if (dt <= 1e-12f || activeIslandCount == 0) {
        return;
    }

    const uint32_t substeps = (std::max)(1u, settings.substeps);
    const float h = dt / static_cast<float>(substeps);
    const size_t manifoldCount = manifolds.size();

    // 1. Warm-start lookup: parallel and read-only on the table. The slot found for each point is remembered so the
    //    write-back does not hash again. Impulses are rescaled when the substep length changed (variable dt or
    //    substep count).
    // Scratch sizes follow the capacity of the caller's containers, so they only grow when those grow.
    growWithHeadroom(warmRefs_, manifolds.capacity() * ContactManifold::kMaxPoints, kInvalidIndex);
    if (settings.warmStarting) {
        CYI_SCOPE("Cyphys/Solver/warmLookup");
        struct LookupCtx {
            TgsSoftSolver* self;
            std::vector<ContactManifold>* manifolds;
            float h;
        } lctx{this, &manifolds, h};
        jobSystem.parallelFor(manifoldCount, 64, [&lctx](size_t begin, size_t end, size_t) {
            for (size_t mi = begin; mi < end; ++mi) {
                ContactManifold& m = (*lctx.manifolds)[mi];
                uint32_t* refs = lctx.self->warmRefs_.data() + mi * ContactManifold::kMaxPoints;
                if (m.isTrigger) {
                    for (uint8_t p = 0; p < m.pointCount; ++p) refs[p] = kInvalidIndex;
                    continue;
                }
                const uint64_t a = m.bodyA.packed();
                const uint64_t b = m.bodyB.packed();
                for (uint8_t p = 0; p < m.pointCount; ++p) {
                    ContactPoint& cp = m.points[p];
                    const uint32_t ref = lctx.self->findWarmSlot(a, b, cp.featureId);
                    refs[p] = ref;
                    if (ref != kInvalidIndex) {
                        const WarmSlot& slot = lctx.self->warmTable_[ref];
                        const float scale = (slot.substepDt > 0.0f) ? (lctx.h / slot.substepDt) : 0.0f;
                        cp.normalImpulse = slot.normalImpulse * scale;
                        cp.tangentImpulse1 = slot.tangentImpulse1 * scale;
                        cp.tangentImpulse2 = slot.tangentImpulse2 * scale;
                    } else {
                        cp.normalImpulse = 0.0f;
                        cp.tangentImpulse1 = 0.0f;
                        cp.tangentImpulse2 = 0.0f;
                    }
                }
            }
        });
    }

    // 2. Per-island scratch ranges (prefix sums, serial & deterministic). Each island owns a disjoint range of the
    //    shared buffers, so scratch ownership never depends on IJobSystem worker indices.
    growWithHeadroom(islandBodyOffset_, islands.size());
    growWithHeadroom(islandContactOffset_, islands.size());
    size_t bodyTotal = 0;
    size_t contactTotal = 0;
    for (size_t i = 0; i < activeIslandCount; ++i) {
        const Island& isl = islands[i];
        islandBodyOffset_[i] = bodyTotal;
        islandContactOffset_[i] = contactTotal;
        if (isl.allSleeping || isl.bodyIndices.empty()) continue;
        // One proxy solver body per manifold for its static / kinematic side.
        bodyTotal += isl.bodyIndices.size() + isl.manifoldIndices.size();
        contactTotal += isl.manifoldIndices.size();
    }
    // bodyTotal <= slots + manifolds (one proxy per manifold), contactTotal <= manifolds.
    growWithHeadroom(solverBodies_, (std::max)(bodyTotal, static_cast<size_t>(bodies.slotCount()) + manifolds.capacity()));
    growWithHeadroom(contactConstraints_, (std::max)(contactTotal, manifolds.capacity()));
    growWithHeadroom(bodyToLocal_, static_cast<size_t>(bodies.slotCount()), kInvalidIndex);

    // 3. Parallel island solve: pack context into a single pointer so std::function stays in its small buffer.
    struct ParallelSolveCtx {
        TgsSoftSolver* self;
        BodyStorage* bodies;
        std::vector<ContactManifold>* manifolds;
        const std::vector<Island>* islands;
        cyskalyr::Vec3 gravity;
        float dt;
        const SolverSettings* settings;
        const SubstepConstraintHooks* hooks;
        const std::vector<std::pair<uint32_t, uint32_t>>* constraintPairs;
    } ctx{this, &bodies, &manifolds, &islands, gravity, dt, &settings, constraintHooks, constraintPairs};

    //    Islands of at least parallelIslandMinConstraints constraints (manifolds, plus joints when hooks solve
    //    them) are coloured (SolverLargeIsland.cpp). The choice depends on the island alone; whether a coloured
    //    island runs on one thread inside this loop or afterwards on every worker only changes the speed (its
    //    stages give the same bits for any number of tasks): an island holding more than a worker's share of the
    //    step's constraints takes every worker.
    growWithHeadroom(islandMode_, islands.size());
    growWithHeadroom(islandLargeSlot_, islands.size());
    const size_t largeMin = settings.parallelIslandMinConstraints;
    const size_t workers = (std::max)(size_t{1}, jobSystem.workerCount());
    auto constraintsOf = [constraintHooks](const Island& isl) noexcept {
        return isl.manifoldIndices.size() + (constraintHooks != nullptr ? isl.constraintIndices.size() : 0);
    };
    size_t constraintTotal = 0;
    for (size_t i = 0; i < activeIslandCount; ++i) {
        const Island& isl = islands[i];
        if (!isl.allSleeping && !isl.bodyIndices.empty()) constraintTotal += constraintsOf(isl);
    }
    uint32_t largeCount = 0;
    bool anyWide = false;
    for (size_t i = 0; i < activeIslandCount; ++i) {
        const Island& isl = islands[i];
        const size_t constraints = constraintsOf(isl);
        uint8_t mode = 0;
        if (largeMin > 0 && constraints >= largeMin && !isl.allSleeping && !isl.bodyIndices.empty()) {
            mode = (workers > 1 && constraints * workers >= constraintTotal) ? 2 : 1;
            islandLargeSlot_[i] = largeCount++;
            anyWide = anyWide || mode == 2;
        }
        islandMode_[i] = mode;
    }
    while (large_.size() < largeCount) large_.push_back(std::make_unique<LargeIslandState>());

    jobSystem.parallelFor(activeIslandCount, 1, [&ctx](size_t begin, size_t end, size_t) {
        TgsSoftSolver& self = *ctx.self;
        for (size_t i = begin; i < end; ++i) {
            const Island& isl = (*ctx.islands)[i];
            const uint8_t mode = self.islandMode_[i];
            if (mode == 0) {
                self.solveSingleIsland(
                    *ctx.bodies, *ctx.manifolds, isl, i, ctx.gravity, ctx.dt, *ctx.settings, ctx.hooks);
            } else if (mode == 1) {
                self.solveLargeIsland(*ctx.bodies, *ctx.manifolds, isl, i, ctx.gravity, ctx.dt, *ctx.settings,
                                      ctx.hooks, ctx.constraintPairs, *self.large_[self.islandLargeSlot_[i]],
                                      nullptr);
            }
        }
    });
    if (anyWide) {
        for (size_t i = 0; i < activeIslandCount; ++i) {
            if (islandMode_[i] != 2) continue;
            solveLargeIsland(bodies, manifolds, islands[i], i, gravity, dt, settings, constraintHooks,
                             constraintPairs, *large_[islandLargeSlot_[i]], &jobSystem);
        }
    }

    // 4. Deterministic warm-start cache write-back (serial, manifold order). Found slots are updated in place;
    //    the table grows (rehash) instead of silently dropping impulses.
    if (settings.warmStarting) {
        CYI_SCOPE("Cyphys/Solver/warmWriteBack");
        size_t misses = 0;
        for (size_t mi = 0; mi < manifoldCount; ++mi) {
            const ContactManifold& m = manifolds[mi];
            if (m.isTrigger) continue;
            const uint32_t* refs = warmRefs_.data() + mi * ContactManifold::kMaxPoints;
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                if (refs[p] == kInvalidIndex) ++misses;
            }
        }
        bool refsValid = true;
        if ((warmOccupied_ + misses) * 2 > warmTable_.size()) {
            size_t cap = warmTable_.size();
            while ((warmOccupied_ + misses) * 2 > cap) cap *= 2;
            rebuildWarmTable(cap, stepIndex, false);
            refsValid = false;
        }
        auto valueOf = [h, stepIndex](const ContactManifold& m, uint8_t p) noexcept {
            const ContactPoint& cp = m.points[p];
            return WarmSlot{m.bodyA.packed(), m.bodyB.packed(), cp.featureId, 1u, cp.normalImpulse,
                            cp.tangentImpulse1, cp.tangentImpulse2, h, stepIndex};
        };
        if (refsValid && jobSystem.workerCount() > 1) {
            // Points found in the table rewrite their slot in parallel. Points sharing a key share the slot:
            // the last one in manifold order writes it, as the serial loop would (owner = highest point + 1).
            if (warmOwnerCapacity_ < warmTable_.size()) {
                warmOwnerCapacity_ = warmTable_.size();
                warmOwner_ = std::make_unique<std::atomic<uint32_t>[]>(warmOwnerCapacity_);
            }
            struct HitCtx {
                TgsSoftSolver* self;
                const std::vector<ContactManifold>* manifolds;
                const decltype(valueOf)* valueOf;
            } hctx{this, &manifolds, &valueOf};
            jobSystem.parallelFor(manifoldCount, 256, [&hctx](size_t begin, size_t end, size_t) {
                for (size_t mi = begin; mi < end; ++mi) {
                    const ContactManifold& m = (*hctx.manifolds)[mi];
                    if (m.isTrigger) continue;
                    const uint32_t* refs = hctx.self->warmRefs_.data() + mi * ContactManifold::kMaxPoints;
                    for (uint8_t p = 0; p < m.pointCount; ++p) {
                        if (refs[p] == kInvalidIndex) continue;
                        const uint32_t mine = static_cast<uint32_t>(mi * ContactManifold::kMaxPoints + p) + 1u;
                        std::atomic<uint32_t>& owner = hctx.self->warmOwner_[refs[p]];
                        uint32_t cur = owner.load(std::memory_order_relaxed);
                        while (cur < mine && !owner.compare_exchange_weak(cur, mine, std::memory_order_relaxed)) {
                        }
                    }
                }
            });
            jobSystem.parallelFor(manifoldCount, 256, [&hctx](size_t begin, size_t end, size_t) {
                for (size_t mi = begin; mi < end; ++mi) {
                    const ContactManifold& m = (*hctx.manifolds)[mi];
                    if (m.isTrigger) continue;
                    const uint32_t* refs = hctx.self->warmRefs_.data() + mi * ContactManifold::kMaxPoints;
                    for (uint8_t p = 0; p < m.pointCount; ++p) {
                        if (refs[p] == kInvalidIndex) continue;
                        const uint32_t mine = static_cast<uint32_t>(mi * ContactManifold::kMaxPoints + p) + 1u;
                        std::atomic<uint32_t>& owner = hctx.self->warmOwner_[refs[p]];
                        // Only the owner writes, then clears the mark for the next step (the others only
                        // compare, and never match 0).
                        if (owner.load(std::memory_order_relaxed) != mine) continue;
                        hctx.self->warmTable_[refs[p]] = (*hctx.valueOf)(m, p);
                        owner.store(0u, std::memory_order_relaxed);
                    }
                }
            });
            // Points not found are inserted serially, in manifold order. They share no key with a found point
            // and a found point's write changes no key or occupancy, so the table ends as the serial loop leaves it.
            if (misses > 0) {
                for (size_t mi = 0; mi < manifoldCount; ++mi) {
                    const ContactManifold& m = manifolds[mi];
                    if (m.isTrigger) continue;
                    const uint32_t* refs = warmRefs_.data() + mi * ContactManifold::kMaxPoints;
                    for (uint8_t p = 0; p < m.pointCount; ++p) {
                        if (refs[p] == kInvalidIndex) upsertWarmSlot(valueOf(m, p));
                    }
                }
            }
        } else {
            // One thread, or the table was rehashed (the slots found are stale): serial, in manifold order.
            for (size_t mi = 0; mi < manifoldCount; ++mi) {
                const ContactManifold& m = manifolds[mi];
                if (m.isTrigger) continue;
                const uint32_t* refs = warmRefs_.data() + mi * ContactManifold::kMaxPoints;
                for (uint8_t p = 0; p < m.pointCount; ++p) {
                    if (refsValid && refs[p] != kInvalidIndex) {
                        warmTable_[refs[p]] = valueOf(m, p);
                    } else {
                        upsertWarmSlot(valueOf(m, p));
                    }
                }
            }
        }
        // Periodic eviction of stale entries (rebuild instead of tombstones: probe chains stay short).
        if ((stepIndex % kWarmEvictionPeriod) == 0ull) {
            rebuildWarmTable(warmTable_.size(), stepIndex, true);
        }
    }
}

void TgsSoftSolver::solveSingleIsland(
    BodyStorage& bodies,
    std::vector<ContactManifold>& manifolds,
    const Island& island,
    size_t islandIndex,
    const cyskalyr::Vec3& gravity,
    float dt,
    const SolverSettings& settings,
    const SubstepConstraintHooks* constraintHooks) {
    CYI_SCOPE("Cyphys/Solver/island");
    if (island.bodyIndices.empty() || island.allSleeping) {
        return;
    }

    // Wake all bodies in an active island
    for (uint32_t idx : island.bodyIndices) {
        bodies.sleeping[idx] = 0;
    }

    const uint32_t substeps = (std::max)(1u, settings.substeps);
    const float h = dt / static_cast<float>(substeps);
    const float invH = 1.0f / h;
    const ContactSolveParams prm = contactSolveParams(settings, h);

    // 1. Gather island bodies into the compact solver array (inertia frozen for the step).
    SolverBody* const sb = solverBodies_.data() + islandBodyOffset_[islandIndex];
    const uint32_t nb = static_cast<uint32_t>(island.bodyIndices.size());
    for (uint32_t k = 0; k < nb; ++k) {
        const uint32_t idx = island.bodyIndices[k];
        bodyToLocal_[idx] = k;
        gatherSolverBody(sb[k], bodies, idx, gravity, h);
    }

    // 2. Prepare contact constraints once per step.
    ContactConstraint* const cons = contactConstraints_.data() + islandContactOffset_[islandIndex];
    SolverBody* const proxies = sb + nb;
    uint32_t consCount = 0;
    for (uint32_t mi : island.manifoldIndices) {
        const ContactManifold& m = manifolds[mi];
        if (!isSolvedContact(m, bodies)) continue;
        prepareContactConstraint(cons[consCount], m, mi, bodies, sb, bodyToLocal_.data(), proxies + consCount,
                                 settings.warmStarting);
        ++consCount;
    }

    const IslandSolveContext hookCtx{
        &island, &bodies, sb, bodyToLocal_.data(), &settings, dt, h, invH, substeps, settings.warmStarting};
    const bool hasJoints = constraintHooks != nullptr && !island.constraintIndices.empty();
    if (hasJoints && constraintHooks->prepare) {
        constraintHooks->prepare(hookCtx);
    }

    for (uint32_t sub = 0; sub < substeps; ++sub) {
        // 1. Integrate gravity, forces and damping into velocities (increments precomputed once per step).
        for (uint32_t k = 0; k < nb; ++k) {
            integrateVelocity(sb[k]);
        }

        // 2. Warm start joints then contacts with the accumulated impulses (TGS Soft).
        if (hasJoints && constraintHooks->warmStart) {
            constraintHooks->warmStart(hookCtx);
        }
        if (settings.warmStarting) {
            for (uint32_t c = 0; c < consCount; ++c) warmStartContact(cons[c]);
        }
        // Separations are current: they were refreshed after the previous position integration.

        // 3. Velocity iterations with soft position bias.
        for (uint32_t iter = 0; iter < settings.velocityIterations; ++iter) {
            if (hasJoints && constraintHooks->solveVelocity) {
                constraintHooks->solveVelocity(hookCtx, true);
            }
            for (uint32_t c = 0; c < consCount; ++c) solveContact(cons[c], true, prm);
        }

        // 4. Integrate COM positions and rotations (deltas relative to the beginning of the step).
        for (uint32_t k = 0; k < nb; ++k) {
            integratePosition(sb[k], h);
        }
        for (uint32_t c = 0; c < consCount; ++c) updateContactSeparation(cons[c]);
        if (hasJoints && constraintHooks->positionsUpdated) {
            constraintHooks->positionsUpdated(hookCtx);
        }

        // 5. Relaxation iterations (no position bias, speculative contacts still honoured).
        for (uint32_t rel = 0; rel < settings.relaxationIterations; ++rel) {
            if (hasJoints && constraintHooks->solveVelocity) {
                constraintHooks->solveVelocity(hookCtx, false);
            }
            for (uint32_t c = 0; c < consCount; ++c) solveContact(cons[c], false, prm);
        }

        for (uint32_t c = 0; c < consCount; ++c) accumulateContactImpulse(cons[c]);
    }

    // 6. Restitution pass after all substeps (Box2D v3).
    for (uint32_t c = 0; c < consCount; ++c) restituteContact(cons[c]);

    if (hasJoints && constraintHooks->finalize) {
        constraintHooks->finalize(hookCtx);
    }

    // 7. Scatter: COM-correct pose update, velocities, world inertia.
    for (uint32_t k = 0; k < nb; ++k) {
        scatterSolverBody(sb[k], bodies, island.bodyIndices[k]);
    }

    // Write back accumulated impulses for warm starting & contact events.
    for (uint32_t c = 0; c < consCount; ++c) writeBackContact(cons[c], manifolds);

    // Clear forces/torques and evaluate island sleep
    evaluateIslandSleep(island, bodies, settings, dt);
}

} // namespace cyphys
