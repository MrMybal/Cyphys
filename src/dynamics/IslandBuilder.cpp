#include "cyphys/dynamics/IslandBuilder.h"

#include <algorithm>

namespace cyphys {

uint32_t IslandBuilder::findRoot(uint32_t x) noexcept {
    while (parent_[x] != x) {
        parent_[x] = parent_[parent_[x]];
        x = parent_[x];
    }
    return x;
}

void IslandBuilder::unite(uint32_t a, uint32_t b) noexcept {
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
    std::vector<Island>& outIslands) {
    const uint32_t n = bodies.slotCount();
    parent_.resize(n);
    rootToIsland_.assign(n, -1);

    for (uint32_t i = 0; i < n; ++i) {
        parent_[i] = i;
    }

    // Unite dynamic bodies connected by non-trigger contacts.
    for (const auto& m : manifolds) {
        if (m.isTrigger || m.pointCount == 0) continue;
        const bool dynA = bodies.motionType[m.indexA] == MotionType::Dynamic;
        const bool dynB = bodies.motionType[m.indexB] == MotionType::Dynamic;
        if (dynA && dynB) {
            unite(m.indexA, m.indexB);
        }
    }

    // Unite dynamic bodies connected by joints/constraints.
    for (const auto& [iA, iB] : constraintBodyPairs) {
        if (iA < n && iB < n && bodies.alive[iA] && bodies.alive[iB]) {
            if (bodies.motionType[iA] == MotionType::Dynamic && bodies.motionType[iB] == MotionType::Dynamic) {
                unite(iA, iB);
            }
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
        isl.frame = IslandFrame{bodies.positionAt(root)};
        rootToIsland_[root] = id;
        return id;
    };

    // Assign dynamic bodies in canonical slot order (0..n-1).
    for (uint32_t i = 0; i < n; ++i) {
        if (!bodies.alive[i] || bodies.motionType[i] != MotionType::Dynamic) {
            continue;
        }
        const uint32_t root = findRoot(i);
        const int32_t islId = getOrCreateIsland(root);
        Island& isl = outIslands[static_cast<size_t>(islId)];
        isl.bodyIndices.push_back(i);
        if (!bodies.sleeping[i]) {
            isl.allSleeping = false;
        }
    }

    // Keep outIslands capacity intact across frames (zero steady-state reallocation).
    // Active islands are [0, islandCount).

    // Assign contact manifolds to their island (guaranteed canonical order since manifolds are sorted).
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
            isl.manifoldIndices.push_back(mi);
            // If a moving kinematic body touches a sleeping dynamic island, wake it!
            const uint32_t otherIdx = (dynIdx == m.indexA) ? m.indexB : m.indexA;
            if (bodies.motionType[otherIdx] == MotionType::Kinematic) {
                if (bodies.linearVelocityAt(otherIdx).lengthSq() > 1e-6f
                    || bodies.angularVelocityAt(otherIdx).lengthSq() > 1e-6f) {
                    isl.allSleeping = false;
                }
            }
        }
    }

    // Assign constraints to their island.
    for (uint32_t ci = 0; ci < static_cast<uint32_t>(constraintBodyPairs.size()); ++ci) {
        const auto [iA, iB] = constraintBodyPairs[ci];
        uint32_t dynIdx = kInvalidIndex;
        if (iA < n && bodies.alive[iA] && bodies.motionType[iA] == MotionType::Dynamic) dynIdx = iA;
        else if (iB < n && bodies.alive[iB] && bodies.motionType[iB] == MotionType::Dynamic) dynIdx = iB;
        if (dynIdx == kInvalidIndex) continue;
        const int32_t islId = rootToIsland_[findRoot(dynIdx)];
        if (islId >= 0) {
            outIslands[static_cast<size_t>(islId)].constraintIndices.push_back(ci);
        }
    }
    return islandCount;
}

} // namespace cyphys
