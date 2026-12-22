#include <CyInsightLib/Macros.hpp>
#include "cyphys/dynamics/Solver.h"
#include "cyphys/world/SavedState.h"
#include "dynamics/SolverInternal.h"
#include "core/Timestep.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <vector>

namespace cyphys {

namespace {

constexpr uint64_t kWarmEvictionPeriod = 32;
constexpr uint64_t kWarmMaxAge = 4;
/// Manifolds per task of the warm-start merge.
constexpr size_t kWarmChunk = 256;

using namespace solver_detail;

} // namespace

TgsSoftSolver::TgsSoftSolver() = default;

TgsSoftSolver::~TgsSoftSolver() = default;

void TgsSoftSolver::clearWarmStartCache() {
    warm_.pairCount = 0;
    warm_.pointCount = 0;
}

namespace {

[[nodiscard]] inline bool warmKeyLess(uint64_t a0, uint64_t b0, uint64_t a1, uint64_t b1) noexcept {
    return a0 != a1 ? a0 < a1 : b0 < b1;
}

template <typename T>
void growWarm(std::vector<T>& v, size_t needed) {
    if (v.size() < needed) v.resize((std::max)({needed, v.size() * 2, size_t{256}}));
}

} // namespace

void TgsSoftSolver::saveState(StateWriter& out) const {
    static_assert(sizeof(WarmPair) == 24 && sizeof(WarmPoint) == 32, "no padding in a saved state");
    out(static_cast<uint32_t>(warm_.pairCount));
    out.array(warm_.pairs.data(), warm_.pairCount);
    out(static_cast<uint32_t>(warm_.pointCount));
    out.array(warm_.points.data(), warm_.pointCount);
}

bool TgsSoftSolver::readState(StateReader& in, bool apply) {
    const auto pairs = in.list<WarmPair>();
    const auto points = in.list<WarmPoint>();
    if (!in.ok()) return false;
    if (!apply) {
        // Sorted, and one after the other in the points: what the merge with the next manifolds relies on.
        uint64_t next = 0;
        for (size_t i = 0; i < pairs.count; ++i) {
            const WarmPair pair = pairs[i];
            if (pair.begin != next || (i != 0 && !warmKeyLess(pairs[i - 1].bodyA, pairs[i - 1].bodyB, pair.bodyA, pair.bodyB))) {
                in.fail();
                return false;
            }
            next += pair.count;
        }
        if (next != points.count) in.fail();
        return in.ok();
    }
    growWarm(warm_.pairs, pairs.count);
    pairs.copyTo(warm_.pairs.data());
    warm_.pairCount = pairs.count;
    growWarm(warm_.points, points.count);
    points.copyTo(warm_.points.data());
    warm_.pointCount = points.count;
    return true;
}

// Merges the manifolds [seqBegin, seqEnd) of the chunk with the cached pairs [oldBegin, oldEnd) into outPairs /
// outPoints: every manifold point receives the impulses cached under (bodyA, bodyB, featureId), rescaled when the
// substep length changed, and a point of the new cache (warmRefs_, relative to the chunk's output); cached points
// that no manifold point matches are carried over. `order` lists the manifolds by pair when the list itself is not
// sorted. Returns false when a pair comes before the previous one (the caller then sorts the manifolds).
bool TgsSoftSolver::warmMergeChunk(ContactManifold* manifolds, const uint32_t* order, WarmChunk& chunk,
                                   WarmPair* outPairs, WarmPoint* outPoints, float h, uint64_t stepIndex) noexcept {
    const WarmPair* const oldPairs = warm_.pairs.data();
    const WarmPoint* const oldPoints = warm_.points.data();
    uint32_t* const allRefs = warmRefs_.data();
    auto at = [order](uint32_t k) noexcept -> uint32_t { return order != nullptr ? order[k] : k; };
    uint32_t o = chunk.oldBegin;
    uint32_t k = chunk.seqBegin;
    uint32_t pairsOut = 0;
    uint32_t pointsOut = 0;
    auto carryPair = [&](const WarmPair& op) noexcept {
        std::copy_n(oldPoints + op.begin, op.count, outPoints + pointsOut);
        outPairs[pairsOut++] = WarmPair{op.bodyA, op.bodyB, pointsOut, op.count};
        pointsOut += op.count;
    };
    while (k < chunk.seqEnd) {
        const ContactManifold& first = manifolds[at(k)];
        const uint64_t a = first.bodyA.packed();
        const uint64_t b = first.bodyB.packed();
        while (o < chunk.oldEnd && warmKeyLess(oldPairs[o].bodyA, oldPairs[o].bodyB, a, b)) carryPair(oldPairs[o++]);

        // The manifolds of the pair, and its points sorted by feature id (ties in manifold order).
        uint64_t* const keys = warmSort_.data() + static_cast<size_t>(k) * ContactManifold::kMaxPoints;
        uint32_t n = 0;
        uint32_t ke = k;
        for (; ke < chunk.seqEnd; ++ke) {
            const uint32_t mi = at(ke);
            const ContactManifold& m = manifolds[mi];
            if (ke != k && (m.bodyA.packed() != a || m.bodyB.packed() != b)) {
                if (!warmKeyLess(a, b, m.bodyA.packed(), m.bodyB.packed())) return false;
                break;
            }
            uint32_t* refs = allRefs + static_cast<size_t>(mi) * ContactManifold::kMaxPoints;
            for (uint32_t p = 0; p < ContactManifold::kMaxPoints; ++p) refs[p] = kInvalidIndex;
            if (m.isTrigger) continue;
            const uint32_t base = (ke - k) * ContactManifold::kMaxPoints;
            for (uint32_t p = 0; p < m.pointCount; ++p) {
                keys[n++] = (static_cast<uint64_t>(m.points[p].featureId) << 32) | (base + p);
            }
        }
        if (n <= 16) {
            for (uint32_t i = 1; i < n; ++i) {
                const uint64_t key = keys[i];
                uint32_t j = i;
                for (; j > 0 && keys[j - 1] > key; --j) keys[j] = keys[j - 1];
                keys[j] = key;
            }
        } else {
            std::sort(keys, keys + n);
        }

        const bool hasOld = o < chunk.oldEnd && oldPairs[o].bodyA == a && oldPairs[o].bodyB == b;
        const WarmPoint* const op = hasOld ? oldPoints + oldPairs[o].begin : nullptr;
        const uint32_t oldCount = hasOld ? oldPairs[o].count : 0u;
        if (hasOld) ++o;
        WarmPoint* const dst = outPoints + pointsOut;
        uint32_t written = 0;
        uint32_t j = 0;
        for (uint32_t i = 0; i < n;) {
            const uint32_t featureId = static_cast<uint32_t>(keys[i] >> 32);
            while (j < oldCount && op[j].featureId < featureId) dst[written++] = op[j++];
            float normalImpulse = 0.0f;
            float tangentImpulse1 = 0.0f;
            float tangentImpulse2 = 0.0f;
            if (j < oldCount && op[j].featureId == featureId) {
                const WarmPoint& cached = op[j++];
                const float scale = (cached.substepDt > 0.0f) ? (h / cached.substepDt) : 0.0f;
                normalImpulse = cached.normalImpulse * scale;
                tangentImpulse1 = cached.tangentImpulse1 * scale;
                tangentImpulse2 = cached.tangentImpulse2 * scale;
            }
            // Points sharing a key (never from the narrow phase) all read the cached impulses; the last one in
            // manifold order owns the cache point and writes it after the solve.
            uint32_t* ownerRef = nullptr;
            do {
                const uint32_t appearance = static_cast<uint32_t>(keys[i]);
                const uint32_t mi = at(k + appearance / ContactManifold::kMaxPoints);
                const uint32_t p = appearance % ContactManifold::kMaxPoints;
                ContactPoint& cp = manifolds[mi].points[p];
                cp.normalImpulse = normalImpulse;
                cp.tangentImpulse1 = tangentImpulse1;
                cp.tangentImpulse2 = tangentImpulse2;
                ownerRef = allRefs + static_cast<size_t>(mi) * ContactManifold::kMaxPoints + p;
                ++i;
            } while (i < n && static_cast<uint32_t>(keys[i] >> 32) == featureId);
            *ownerRef = pointsOut + written;
            dst[written++] = WarmPoint{stepIndex, featureId, 0.0f, 0.0f, 0.0f, h};
        }
        while (j < oldCount) dst[written++] = op[j++];
        if (written > 0) {
            outPairs[pairsOut++] = WarmPair{a, b, pointsOut, written};
            pointsOut += written;
        }
        k = ke;
    }
    while (o < chunk.oldEnd) carryPair(oldPairs[o++]);
    chunk.pairsOut = pairsOut;
    chunk.pointsOut = pointsOut;
    return true;
}

void TgsSoftSolver::warmLookup(std::vector<ContactManifold>& manifolds, float h, uint64_t stepIndex,
                               IJobSystem& jobSystem) {
    const size_t count = manifolds.size();
    ContactManifold* const ms = manifolds.data();
    const size_t capacity = manifolds.capacity();
    growWithHeadroom(warmSort_, capacity * ContactManifold::kMaxPoints);
    const size_t oldPairs = warm_.pairCount;
    const size_t oldPoints = warm_.pointCount;
    // A chunk writes at most the cached pairs and points of its range plus those of its manifolds.
    growWarm(warmNext_.pairs, oldPairs + capacity);
    growWarm(warmNext_.points, oldPoints + capacity * ContactManifold::kMaxPoints);

    // Chunks start on a pair boundary and take the cached pairs from their first key up to the next chunk's.
    const size_t chunkCount = (jobSystem.workerCount() > 1 && count >= 2 * kWarmChunk) ? (count + kWarmChunk - 1) / kWarmChunk : 1;
    growWithHeadroom(warmChunks_, chunkCount);
    bool sorted = true;
    warmChunks_[0].seqBegin = 0;
    warmChunks_[0].oldBegin = 0;
    for (size_t c = 1; c < chunkCount && sorted; ++c) {
        size_t s = c * kWarmChunk;
        while (s < count && ms[s].bodyA == ms[s - 1].bodyA && ms[s].bodyB == ms[s - 1].bodyB) ++s;
        uint32_t bound = static_cast<uint32_t>(oldPairs);
        if (s < count) {
            const uint64_t a = ms[s].bodyA.packed();
            const uint64_t b = ms[s].bodyB.packed();
            sorted = warmKeyLess(ms[s - 1].bodyA.packed(), ms[s - 1].bodyB.packed(), a, b);
            const WarmPair* const first = warm_.pairs.data();
            bound = static_cast<uint32_t>(std::lower_bound(first, first + oldPairs, 0, [a, b](const WarmPair& pr, int) noexcept {
                return warmKeyLess(pr.bodyA, pr.bodyB, a, b);
            }) - first);
        }
        sorted = sorted && bound >= warmChunks_[c - 1].oldBegin;
        warmChunks_[c].seqBegin = static_cast<uint32_t>(s);
        warmChunks_[c].oldBegin = bound;
        warmChunks_[c - 1].seqEnd = static_cast<uint32_t>(s);
        warmChunks_[c - 1].oldEnd = bound;
    }
    warmChunks_[chunkCount - 1].seqEnd = static_cast<uint32_t>(count);
    warmChunks_[chunkCount - 1].oldEnd = static_cast<uint32_t>(oldPairs);

    bool merged = false;
    if (sorted && chunkCount == 1) {
        merged = warmMergeChunk(ms, nullptr, warmChunks_[0], warmNext_.pairs.data(), warmNext_.points.data(), h, stepIndex);
    } else if (sorted) {
        growWarm(warmStage_.pairs, oldPairs + capacity);
        growWarm(warmStage_.points, oldPoints + capacity * ContactManifold::kMaxPoints);
        uint32_t pairOffset = 0;
        uint32_t pointOffset = 0;
        const WarmPair* const cachedPairs = warm_.pairs.data();
        auto pointsBefore = [cachedPairs, oldPairs, oldPoints](uint32_t pair) noexcept {
            return pair < oldPairs ? cachedPairs[pair].begin : static_cast<uint32_t>(oldPoints);
        };
        for (size_t c = 0; c < chunkCount; ++c) {
            WarmChunk& ch = warmChunks_[c];
            ch.pairOffset = pairOffset;
            ch.pointOffset = pointOffset;
            const uint32_t chunkManifolds = ch.seqEnd - ch.seqBegin;
            pairOffset += (ch.oldEnd - ch.oldBegin) + chunkManifolds;
            pointOffset += (pointsBefore(ch.oldEnd) - pointsBefore(ch.oldBegin)) + chunkManifolds * ContactManifold::kMaxPoints;
        }
        std::atomic<bool> inOrder{true};
        struct MergeCtx {
            TgsSoftSolver* self;
            ContactManifold* manifolds;
            std::atomic<bool>* inOrder;
            float h;
            uint64_t stepIndex;
        } mctx{this, ms, &inOrder, h, stepIndex};
        jobSystem.parallelFor(chunkCount, 1, [&mctx](size_t begin, size_t end, size_t) {
            TgsSoftSolver& self = *mctx.self;
            for (size_t c = begin; c < end; ++c) {
                WarmChunk& ch = self.warmChunks_[c];
                if (!self.warmMergeChunk(mctx.manifolds, nullptr, ch, self.warmStage_.pairs.data() + ch.pairOffset,
                                         self.warmStage_.points.data() + ch.pointOffset, mctx.h, mctx.stepIndex)) {
                    mctx.inOrder->store(false, std::memory_order_relaxed);
                }
            }
        });
        if (inOrder.load(std::memory_order_relaxed)) {
            // Pack the chunks one after the other: pairs and points keep their order.
            uint32_t pairFinal = 0;
            uint32_t pointFinal = 0;
            for (size_t c = 0; c < chunkCount; ++c) {
                WarmChunk& ch = warmChunks_[c];
                ch.pairFinal = pairFinal;
                ch.pointFinal = pointFinal;
                pairFinal += ch.pairsOut;
                pointFinal += ch.pointsOut;
            }
            TgsSoftSolver* const self = this;
            jobSystem.parallelFor(chunkCount, 1, [self](size_t begin, size_t end, size_t) {
                for (size_t c = begin; c < end; ++c) {
                    const WarmChunk& ch = self->warmChunks_[c];
                    std::copy_n(self->warmStage_.points.data() + ch.pointOffset, ch.pointsOut,
                                self->warmNext_.points.data() + ch.pointFinal);
                    const WarmPair* src = self->warmStage_.pairs.data() + ch.pairOffset;
                    WarmPair* dst = self->warmNext_.pairs.data() + ch.pairFinal;
                    for (uint32_t i = 0; i < ch.pairsOut; ++i) {
                        dst[i] = src[i];
                        dst[i].begin += ch.pointFinal;
                    }
                    uint32_t* refs = self->warmRefs_.data() + static_cast<size_t>(ch.seqBegin) * ContactManifold::kMaxPoints;
                    const size_t refCount = static_cast<size_t>(ch.seqEnd - ch.seqBegin) * ContactManifold::kMaxPoints;
                    for (size_t i = 0; i < refCount; ++i) {
                        if (refs[i] != kInvalidIndex) refs[i] += ch.pointFinal;
                    }
                }
            });
            warmChunks_[0].pairsOut = pairFinal;
            warmChunks_[0].pointsOut = pointFinal;
            merged = true;
        }
    }
    if (!merged) {
        // A manifold list that is not sorted by pair (never the world's): merge through a sorted index.
        growWithHeadroom(warmOrder_, capacity);
        for (size_t i = 0; i < count; ++i) warmOrder_[i] = static_cast<uint32_t>(i);
        std::sort(warmOrder_.begin(), warmOrder_.begin() + static_cast<std::ptrdiff_t>(count), [ms](uint32_t x, uint32_t y) noexcept {
            const uint64_t ax = ms[x].bodyA.packed(), bx = ms[x].bodyB.packed();
            const uint64_t ay = ms[y].bodyA.packed(), by = ms[y].bodyB.packed();
            if (ax != ay || bx != by) return warmKeyLess(ax, bx, ay, by);
            return x < y;
        });
        WarmChunk& ch = warmChunks_[0];
        ch.seqBegin = 0;
        ch.seqEnd = static_cast<uint32_t>(count);
        ch.oldBegin = 0;
        ch.oldEnd = static_cast<uint32_t>(oldPairs);
        (void)warmMergeChunk(ms, warmOrder_.data(), ch, warmNext_.pairs.data(), warmNext_.points.data(), h, stepIndex);
    }
    warmNext_.pairCount = warmChunks_[0].pairsOut;
    warmNext_.pointCount = warmChunks_[0].pointsOut;
    // Swap the storage itself: moving the aggregate constructs temporary vectors and allocates
    // their iterator proxies in MSVC Debug on every step.
    warm_.pairs.swap(warmNext_.pairs);
    warm_.points.swap(warmNext_.points);
    std::swap(warm_.pairCount, warmNext_.pairCount);
    std::swap(warm_.pointCount, warmNext_.pointCount);
}

void TgsSoftSolver::warmWriteBack(const std::vector<ContactManifold>& manifolds, uint64_t stepIndex,
                                  IJobSystem& jobSystem) {
    // Every cache point has one owner among the manifold points: any order gives the same cache.
    struct WriteCtx {
        TgsSoftSolver* self;
        const ContactManifold* manifolds;
    } wctx{this, manifolds.data()};
    jobSystem.parallelFor(manifolds.size(), 256, [&wctx](size_t begin, size_t end, size_t) {
        WarmPoint* const points = wctx.self->warm_.points.data();
        for (size_t mi = begin; mi < end; ++mi) {
            const ContactManifold& m = wctx.manifolds[mi];
            if (m.isTrigger) continue;
            const uint32_t* refs = wctx.self->warmRefs_.data() + mi * ContactManifold::kMaxPoints;
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                if (refs[p] == kInvalidIndex) continue;
                const ContactPoint& cp = m.points[p];
                WarmPoint& wp = points[refs[p]];
                wp.normalImpulse = cp.normalImpulse;
                wp.tangentImpulse1 = cp.tangentImpulse1;
                wp.tangentImpulse2 = cp.tangentImpulse2;
            }
        }
    });
    // Points no manifold wrote for more than kWarmMaxAge steps leave the cache every kWarmEvictionPeriod steps.
    if ((stepIndex % kWarmEvictionPeriod) == 0ull) {
        WarmPair* const pairs = warm_.pairs.data();
        WarmPoint* const points = warm_.points.data();
        uint32_t pairsOut = 0;
        uint32_t pointsOut = 0;
        for (size_t i = 0; i < warm_.pairCount; ++i) {
            const WarmPair pr = pairs[i];
            const uint32_t begin = pointsOut;
            for (uint32_t k = 0; k < pr.count; ++k) {
                const WarmPoint& wp = points[pr.begin + k];
                if (stepIndex > wp.lastStep + kWarmMaxAge) continue;
                points[pointsOut++] = wp;
            }
            if (pointsOut != begin) pairs[pairsOut++] = WarmPair{pr.bodyA, pr.bodyB, begin, pointsOut - begin};
        }
        warm_.pairCount = pairsOut;
        warm_.pointCount = pointsOut;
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
    if (!isTimestep(dt) || activeIslandCount == 0) {
        return;
    }

    const uint32_t substeps = (std::max)(1u, settings.substeps);
    const float h = dt / static_cast<float>(substeps);

    // 1. Warm-start lookup: one merge of the manifold list with the cache, both sorted by pair, split into chunks
    //    that run in parallel. Every point receives its cached impulses (rescaled when the substep length changed:
    //    variable dt or substep count) and its place in the cache of this step, written after the solve.
    // Scratch sizes follow the capacity of the caller's containers, so they only grow when those grow.
    growWithHeadroom(warmRefs_, manifolds.capacity() * ContactManifold::kMaxPoints, kInvalidIndex);
    if (settings.warmStarting) {
        CYI_SCOPE("Cyphys/Solver/warmLookup");
        warmLookup(manifolds, h, stepIndex, jobSystem);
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
    growWithHeadroom(solverMotions_, solverBodies_.size());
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

    // 4. Warm-start cache write-back: every point writes its own cache point.
    if (settings.warmStarting) {
        CYI_SCOPE("Cyphys/Solver/warmWriteBack");
        warmWriteBack(manifolds, stepIndex, jobSystem);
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
    SolverBodyMotion* const mo = solverMotions_.data() + islandBodyOffset_[islandIndex];
    const uint32_t nb = static_cast<uint32_t>(island.bodyIndices.size());
    for (uint32_t k = 0; k < nb; ++k) {
        const uint32_t idx = island.bodyIndices[k];
        bodyToLocal_[idx] = k;
        gatherSolverBody(sb[k], mo[k], bodies, idx, gravity, h);
    }

    // 2. Prepare contact constraints once per step.
    ContactConstraint* const cons = contactConstraints_.data() + islandContactOffset_[islandIndex];
    SolverBody* const proxies = sb + nb;
    SolverBodyMotion* const proxyMotions = mo + nb;
    uint32_t consCount = 0;
    for (uint32_t mi : island.manifoldIndices) {
        const ContactManifold& m = manifolds[mi];
        if (!isSolvedContact(m, bodies)) continue;
        prepareContactConstraint(cons[consCount], m, mi, bodies, sb, mo, bodyToLocal_.data(), proxies + consCount,
                                 settings.warmStarting);
        ++consCount;
    }

    const IslandSolveContext hookCtx{
        &island, &bodies, sb, mo, bodyToLocal_.data(), &settings, dt, h, invH, substeps, settings.warmStarting};
    const bool hasJoints = constraintHooks != nullptr && !island.constraintIndices.empty();
    if (hasJoints && constraintHooks->prepare) {
        constraintHooks->prepare(hookCtx);
    }

    for (uint32_t sub = 0; sub < substeps; ++sub) {
        // 1. Integrate gravity, forces and damping into velocities (increments precomputed once per step).
        for (uint32_t k = 0; k < nb; ++k) {
            integrateVelocity(sb[k], mo[k]);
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
            integratePosition(sb[k], mo[k], h);
        }
        if (island.touchesMovingKinematic) {
            for (uint32_t c = 0; c < consCount; ++c) {
                if (cons[c].a == proxies + c || cons[c].b == proxies + c) moveProxy(proxies[c], proxyMotions[c], h);
            }
        }
        for (uint32_t c = 0; c < consCount; ++c) updateContactSeparation(cons[c], sb, mo);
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
        scatterSolverBody(sb[k], mo[k], bodies, island.bodyIndices[k]);
    }

    // Write back accumulated impulses for warm starting & contact events.
    for (uint32_t c = 0; c < consCount; ++c) writeBackContact(cons[c], manifolds);

    // Clear forces/torques and evaluate island sleep
    evaluateIslandSleep(island, bodies, settings, dt);
}

} // namespace cyphys
