#include <CyInsightLib/Macros.hpp>
#include "cyphys/dynamics/IslandBuilder.h"

#include <algorithm>

namespace cyphys {

namespace {

/// push_back with doubling growth: island lists are reused across frames, so a slowly growing island should not
/// reallocate every few frames (std::vector grows by 1.5x on MSVC).
inline void pushGrow(std::vector<uint32_t>& v, uint32_t value) {
    if (v.size() == v.capacity()) {
        v.reserve(v.capacity() * 2 + 64);
    }
    v.push_back(value);
}

/// Slots a look at every slot may cost before sorting the stamped sleeping bodies is the cheaper way.
constexpr size_t kSlotsPerSortedBody = 24;

[[nodiscard]] inline bool isMovingKinematic(const BodyStorage& bodies, uint32_t idx) noexcept {
    return bodies.motionType[idx] == MotionType::Kinematic
        && (cyskalyr::lengthSquared(bodies.linearVelocityAt(idx)) > 0.0f || cyskalyr::lengthSquared(bodies.angularVelocityAt(idx)) > 0.0f);
}

} // namespace

void IslandBuilder::touch(uint32_t x) noexcept {
    if (stamp_[x] != epoch_) {
        stamp_[x] = epoch_;
        parent_[x] = x;
        rootToIsland_[x] = -1;
    }
}

uint32_t IslandBuilder::findRoot(uint32_t x) noexcept {
    while (parent_[x] != x) {
        parent_[x] = parent_[parent_[x]];
        x = parent_[x];
    }
    return x;
}

void IslandBuilder::unite(uint32_t a, uint32_t b) noexcept {
    touch(a);
    touch(b);
    const uint32_t ra = findRoot(a);
    const uint32_t rb = findRoot(b);
    if (ra == rb) return;
    // Always keep smaller index as canonical root for strict determinism!
    if (ra < rb) {
        parent_[rb] = ra;
    } else {
        parent_[ra] = rb;
    }
}

size_t IslandBuilder::build(
    const BodyStorage& bodies,
    const std::vector<ContactManifold>& manifolds,
    const std::vector<std::pair<uint32_t, uint32_t>>& constraintBodyPairs,
    std::vector<Island>& outIslands,
    const std::vector<uint32_t>* movingBodies) {
    CYI_SCOPE("Cyphys/World/buildIslands");
    const uint32_t n = bodies.slotCount();
    if (parent_.size() < n) {
        parent_.resize(n, 0u);
        stamp_.resize(n, 0u);
        rootToIsland_.resize(n, -1);
    }
    // Epoch stamping replaces the O(slots) re-initialisation of the union-find arrays every frame.
    if (++epoch_ == 0u) {
        std::fill(stamp_.begin(), stamp_.end(), 0u);
        epoch_ = 1u;
    }

    // With the moving bodies at hand, the sleeping bodies stamped below are noted, each one the first time a
    // contact or a joint refers to it: together with the moving ones they are every body that gets an island.
    stampedAsleep_.clear();
    const bool noteAsleep = movingBodies != nullptr;
    const auto note = [&](uint32_t x) {
        if (stamp_[x] != epoch_ && bodies.sleeping[x] != 0) {
            pushGrow(stampedAsleep_, x);
        }
    };

    // Unite dynamic bodies connected by non-trigger contacts. Bodies touching anything are stamped so that a
    // sleeping body in contact with an awake one gets an island (and is woken by the solver).
    for (const auto& m : manifolds) {
        if (m.isTrigger || m.pointCount == 0) continue;
        const bool dynA = bodies.motionType[m.indexA] == MotionType::Dynamic;
        const bool dynB = bodies.motionType[m.indexB] == MotionType::Dynamic;
        if (noteAsleep) {
            if (dynA) note(m.indexA);
            if (dynB) note(m.indexB);
        }
        if (dynA && dynB) {
            unite(m.indexA, m.indexB);
        } else if (dynA) {
            touch(m.indexA);
        } else if (dynB) {
            touch(m.indexB);
        }
    }

    // Unite dynamic bodies connected by joints/constraints.
    for (const auto& [iA, iB] : constraintBodyPairs) {
        if (iA >= n || iB >= n || !bodies.alive[iA] || !bodies.alive[iB]) continue;
        const bool dynA = bodies.motionType[iA] == MotionType::Dynamic;
        const bool dynB = bodies.motionType[iB] == MotionType::Dynamic;
        if (noteAsleep) {
            if (dynA) note(iA);
            if (dynB && iB != iA) note(iB);
        }
        if (dynA && dynB) {
            unite(iA, iB);
        } else if (dynA) {
            touch(iA);
        } else if (dynB) {
            touch(iB);
        }
    }

    // Reuse Island vector capacity across frames (avoid reallocations in steady state).
    size_t islandCount = 0;

    auto getOrCreateIsland = [&](uint32_t root) -> int32_t {
        if (rootToIsland_[root] >= 0) {
            return rootToIsland_[root];
        }
        const int32_t id = static_cast<int32_t>(islandCount++);
        if (islandCount > outIslands.size()) {
            outIslands.emplace_back();
            outIslands.back().bodyIndices.reserve(32);
            outIslands.back().manifoldIndices.reserve(64);
            outIslands.back().constraintIndices.reserve(16);
        }
        Island& isl = outIslands[static_cast<size_t>(id)];
        isl.bodyIndices.clear();
        isl.manifoldIndices.clear();
        isl.constraintIndices.clear();
        isl.allSleeping = true;
        isl.touchesMovingKinematic = false;
        isl.origin = bodies.positionAt(root);
        rootToIsland_[root] = id;
        return id;
    };

    // Assign dynamic bodies in canonical slot order (0..n-1): awake bodies and stamped (touched) sleeping bodies.
    // Sorting the stamped sleeping bodies costs more per body than a look at a slot: with many of them (a world
    // of sleeping jointed bodies), every slot is visited.
    if (movingBodies == nullptr || stampedAsleep_.size() * kSlotsPerSortedBody > n) {
        for (uint32_t i = 0; i < n; ++i) {
            if (!bodies.alive[i] || bodies.motionType[i] != MotionType::Dynamic) {
                continue;
            }
            const bool stamped = stamp_[i] == epoch_;
            if (!stamped && bodies.sleeping[i]) {
                continue;
            }
            if (!stamped) {
                touch(i);
            }
            const uint32_t root = findRoot(i);
            const int32_t islId = getOrCreateIsland(root);
            Island& isl = outIslands[static_cast<size_t>(islId)];
            pushGrow(isl.bodyIndices, i);
            if (!bodies.sleeping[i]) {
                isl.allSleeping = false;
            }
        }
    } else {
        // The moving bodies and the stamped sleeping ones, merged in slot order: the bodies the loop above
        // keeps, in the same order. (The loop is written twice so that the one above stays what it was.)
        std::sort(stampedAsleep_.begin(), stampedAsleep_.end());
        const uint32_t* const moving = movingBodies->data();
        const size_t movingCount = movingBodies->size();
        const uint32_t* const asleep = stampedAsleep_.data();
        const size_t asleepCount = stampedAsleep_.size();
        size_t a = 0;
        size_t b = 0;
        for (;;) {
            const uint32_t fromMoving = a < movingCount ? moving[a] : kInvalidIndex;
            const uint32_t fromAsleep = b < asleepCount ? asleep[b] : kInvalidIndex;
            const uint32_t i = (std::min)(fromMoving, fromAsleep);
            if (i >= n) break;
            a += fromMoving == i ? 1u : 0u;
            b += fromAsleep == i ? 1u : 0u;
            if (!bodies.alive[i] || bodies.motionType[i] != MotionType::Dynamic) {
                continue;
            }
            const bool stamped = stamp_[i] == epoch_;
            if (!stamped && bodies.sleeping[i]) {
                continue;
            }
            if (!stamped) {
                touch(i);
            }
            const uint32_t root = findRoot(i);
            const int32_t islId = getOrCreateIsland(root);
            Island& isl = outIslands[static_cast<size_t>(islId)];
            pushGrow(isl.bodyIndices, i);
            if (!bodies.sleeping[i]) {
                isl.allSleeping = false;
            }
        }
    }

    // Keep outIslands capacity intact across frames (zero steady-state reallocation).
    // Active islands are [0, islandCount).

    // Assign contact manifolds to their island (canonical order: manifolds follow the sorted broad-phase pairs).
    for (uint32_t mi = 0; mi < static_cast<uint32_t>(manifolds.size()); ++mi) {
        const auto& m = manifolds[mi];
        if (m.isTrigger || m.pointCount == 0) continue;
        uint32_t dynIdx = kInvalidIndex;
        if (bodies.motionType[m.indexA] == MotionType::Dynamic) {
            dynIdx = m.indexA;
        } else if (bodies.motionType[m.indexB] == MotionType::Dynamic) {
            dynIdx = m.indexB;
        }
        if (dynIdx == kInvalidIndex) continue;
        const int32_t islId = rootToIsland_[findRoot(dynIdx)];
        if (islId >= 0) {
            Island& isl = outIslands[static_cast<size_t>(islId)];
            pushGrow(isl.manifoldIndices, mi);
            // A moving kinematic body wakes the island and keeps it awake.
            const uint32_t otherIdx = (dynIdx == m.indexA) ? m.indexB : m.indexA;
            if (isMovingKinematic(bodies, otherIdx)) {
                isl.allSleeping = false;
                isl.touchesMovingKinematic = true;
            }
        }
    }

    // Assign constraints to their island (joints wake and keep awake exactly like contacts).
    for (uint32_t ci = 0; ci < static_cast<uint32_t>(constraintBodyPairs.size()); ++ci) {
        const auto [iA, iB] = constraintBodyPairs[ci];
        if (iA >= n || iB >= n || !bodies.alive[iA] || !bodies.alive[iB]) continue;
        uint32_t dynIdx = kInvalidIndex;
        if (bodies.motionType[iA] == MotionType::Dynamic) dynIdx = iA;
        else if (bodies.motionType[iB] == MotionType::Dynamic) dynIdx = iB;
        if (dynIdx == kInvalidIndex) continue;
        const int32_t islId = rootToIsland_[findRoot(dynIdx)];
        if (islId >= 0) {
            Island& isl = outIslands[static_cast<size_t>(islId)];
            pushGrow(isl.constraintIndices, ci);
            const uint32_t otherIdx = (dynIdx == iA) ? iB : iA;
            if (isMovingKinematic(bodies, otherIdx)) {
                isl.allSleeping = false;
                isl.touchesMovingKinematic = true;
            }
        }
    }
    return islandCount;
}

} // namespace cyphys
