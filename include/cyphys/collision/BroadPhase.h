#pragma once

#include "cyphys/collision/Channels.h"
#include "cyphys/collision/FunctionRef.h"
#include "cyphys/core/Types.h"
#include <cyskalyr/geom/Aabb.h>

#include <array>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

namespace cyphys {

struct BroadPhasePair {
    BodyId a = BodyId::invalid();
    BodyId b = BodyId::invalid();

    [[nodiscard]] constexpr bool operator==(const BroadPhasePair& o) const noexcept = default;
    [[nodiscard]] constexpr bool operator<(const BroadPhasePair& o) const noexcept {
        if (a != o.a) {
            return a < o.a;
        }
        return b < o.b;
    }
};

/// Dynamic Bounding Volume Tree in LWC double coordinates (cyskalyr::DAabb).
class Dbvt {
public:
    static constexpr int32_t kNullNode = -1;

    Dbvt() = default;

    int32_t insert(BodyId id, const cyskalyr::DAabb& bounds);
    void remove(int32_t proxyId);
    bool update(int32_t proxyId, const cyskalyr::DAabb& newBounds, const cyskalyr::DVec3& displacement = cyskalyr::DVec3::zero());

    [[nodiscard]] cyskalyr::DAabb fatBounds(int32_t proxyId) const noexcept {
        return nodes_[static_cast<size_t>(proxyId)].bounds;
    }

    [[nodiscard]] BodyId bodyId(int32_t proxyId) const noexcept {
        return nodes_[static_cast<size_t>(proxyId)].bodyId;
    }

    void queryAabb(const cyskalyr::DAabb& box, FunctionRef<void(BodyId)> callback) const;
    void queryRay(
        const cyskalyr::DVec3& origin,
        const cyskalyr::DVec3& dir,
        double maxT,
        FunctionRef<void(BodyId, double tMin)> callback) const;

    [[nodiscard]] size_t leafCount() const noexcept { return leafCount_; }

private:
    struct Node {
        cyskalyr::DAabb bounds{}; // CySkalyr's box: the queries test it without converting
        BodyId bodyId = BodyId::invalid();
        int32_t parent = kNullNode;
        int32_t left = kNullNode;
        int32_t right = kNullNode;
        int32_t height = -1; // -1 means free
        int32_t nextFree = kNullNode;

        [[nodiscard]] bool isLeaf() const noexcept { return left == kNullNode; }
    };

    int32_t allocateNode();
    void freeNode(int32_t nodeId);
    void insertLeaf(int32_t leaf);
    void removeLeaf(int32_t leaf);
    int32_t balance(int32_t nodeA);

    std::vector<Node> nodes_;
    int32_t root_ = kNullNode;
    int32_t freeList_ = kNullNode;
    size_t leafCount_ = 0;
    double fatMargin_ = 10.0; // cm
};

/// Multi-layer Broad-Phase separating Static, Dynamic, QueryOnly, and Visibility trees.
class MultiLayerBroadPhase {
public:
    void insert(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds);
    void update(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds, const cyskalyr::DVec3& displacement = cyskalyr::DVec3::zero());
    void remove(BroadPhaseLayer layer, BodyId id);
    void clear();

    void queryAabb(
        BroadPhaseLayerMask layerMask,
        const cyskalyr::DAabb& box,
        FunctionRef<void(BodyId)> callback) const;

    void queryRay(
        BroadPhaseLayerMask layerMask,
        const cyskalyr::DVec3& origin,
        const cyskalyr::DVec3& dir,
        double maxT,
        FunctionRef<void(BodyId, double tMin)> callback) const;

    /// Computes deterministically sorted overlapping pairs (Dynamic vs Dynamic + Dynamic vs Static).
    /// Inactive (sleeping) dynamic proxies do not query the static tree and inactive-vs-inactive dynamic pairs
    /// are skipped (the narrow phase would discard them anyway); the output stays canonically sorted.
    void computeOverlappingPairs(std::vector<BroadPhasePair>& outPairs) const;

    /// Marks a dynamic proxy as active (awake) or inactive (sleeping). Proxies are active by default; the
    /// world should call this when a body falls asleep / wakes up. Unknown ids are ignored.
    void setActive(BodyId id, bool active) noexcept;

    [[nodiscard]] size_t count(BroadPhaseLayer layer) const noexcept {
        return trees_[static_cast<size_t>(layer)].leafCount();
    }

private:
    struct ProxyEntry {
        BroadPhaseLayer layer = BroadPhaseLayer::Dynamic;
        int32_t proxyId = Dbvt::kNullNode;
        /// Index into dynamicBodies_ (Dynamic layer only): O(1) swap-remove instead of std::find.
        uint32_t dynamicIndex = 0xFFFFFFFFu;
        bool active = true;
    };

    std::array<Dbvt, static_cast<size_t>(BroadPhaseLayer::Count)> trees_;
    std::unordered_map<uint64_t, ProxyEntry> proxyMap_;
    std::vector<BodyId> dynamicBodies_;
    uint32_t inactiveDynamicCount_ = 0;
};

} // namespace cyphys
