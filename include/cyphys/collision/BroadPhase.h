#pragma once

#include "cyphys/collision/Channels.h"
#include "cyphys/collision/FunctionRef.h"
#include "cyphys/core/Types.h"
#include <cyskalyr/geom/Aabb.h>

#include <array>
#include <cstdint>
#include <utility>
#include <vector>

namespace cyphys {

class IJobSystem;

struct BroadPhasePair {
    BodyId a = BodyId::invalid();
    BodyId b = BodyId::invalid();

    static constexpr bool kPlainState = true; // no padding: see SavedState

    [[nodiscard]] constexpr bool operator==(const BroadPhasePair& o) const noexcept = default;
    [[nodiscard]] constexpr bool operator<(const BroadPhasePair& o) const noexcept {
        if (a != o.a) {
            return a < o.a;
        }
        return b < o.b;
    }
};

class StateReader;
class StateWriter;

/// Dynamic Bounding Volume Tree in LWC double coordinates (cyskalyr::DAabb).
class Dbvt {
public:
    static constexpr int32_t kNullNode = -1;
    /// What the fat bounds of a proxy have on each side beyond the bounds of its body.
    static constexpr double kFatMargin = 10.0; // cm

    Dbvt() = default;

    int32_t insert(BodyId id, const cyskalyr::DAabb& bounds);
    /// insert() and update() with the fat bounds themselves. widenOnly: as enlarge(), the leaf stays where it is.
    int32_t insertFat(BodyId id, const cyskalyr::DAabb& fatBounds);
    void setFatBounds(int32_t proxyId, const cyskalyr::DAabb& fatBounds, bool widenOnly);
    void remove(int32_t proxyId);
    bool update(int32_t proxyId, const cyskalyr::DAabb& newBounds, const cyskalyr::DVec3& displacement = cyskalyr::DVec3::zero());
    /// Same leaf bounds as update(), but the leaf stays where it is: its ancestors are only widened to cover it.
    /// Much cheaper than a reinsertion and still correct, but the tree loosens: meant for a tree that is about to
    /// be rebuilt (counted as a reinsertion, so the rebuild policy sees it).
    bool enlarge(int32_t proxyId, const cyskalyr::DAabb& newBounds, const cyskalyr::DVec3& displacement = cyskalyr::DVec3::zero());

    [[nodiscard]] cyskalyr::DAabb fatBounds(int32_t proxyId) const noexcept {
        return nodes_[static_cast<size_t>(proxyId)].bounds;
    }

    /// True when `bounds` still lies inside the proxy's fat bounds (update() would not touch the tree).
    [[nodiscard]] bool fits(int32_t proxyId, const cyskalyr::DAabb& bounds) const noexcept {
        return cyskalyr::contains(nodes_[static_cast<size_t>(proxyId)].bounds, bounds);
    }

    [[nodiscard]] BodyId bodyId(int32_t proxyId) const noexcept {
        return nodes_[static_cast<size_t>(proxyId)].bodyId;
    }

    void queryAabb(const cyskalyr::DAabb& box, FunctionRef<void(BodyId)> callback) const;
    /// Same walk as queryAabb, reporting leaf proxy ids (whose bodyId() and leafActive() can be read).
    void queryAabbProxies(const cyskalyr::DAabb& box, FunctionRef<void(int32_t proxyId)> callback) const;
    void queryRay(
        const cyskalyr::DVec3& origin,
        const cyskalyr::DVec3& dir,
        double maxT,
        FunctionRef<void(BodyId, double tMin)> callback) const;

    /// Closest-first ray walk: children are visited nearest entry first and every node entering beyond the
    /// value `callback` returns (the caller's best hit so far, initially maxT) is skipped. Leaves entering at
    /// exactly that value are still reported, so ties can be broken by the caller.
    void queryRayClosest(
        const cyskalyr::DVec3& origin,
        const cyskalyr::DVec3& dir,
        double maxT,
        FunctionRef<double(BodyId, double tMin)> callback) const;

    /// The same walk for a box moved by `displacement`: `callback` receives the fraction of the displacement at which the
    /// box reaches the leaf (0 for all of them when the move is shorter than the box), and returns the best one so far
    /// (initially maxFraction).
    void queryBoxCastClosest(
        const cyskalyr::DAabb& box,
        const cyskalyr::DVec3& displacement,
        double maxFraction,
        FunctionRef<double(BodyId, double tMin)> callback) const;

    [[nodiscard]] size_t leafCount() const noexcept { return leafCount_; }

    /// Activity flag stored on a leaf (dynamic layer: false while the body sleeps).
    void setLeafActive(int32_t proxyId, bool active) noexcept {
        nodes_[static_cast<size_t>(proxyId)].inactive = active ? 0 : 1;
    }
    [[nodiscard]] bool leafActive(int32_t proxyId) const noexcept {
        return nodes_[static_cast<size_t>(proxyId)].inactive == 0;
    }

    /// Rebuilds the tree top-down from its leaves (proxy ids, fat bounds and flags are kept). Incremental
    /// insertion shapes a tree by insertion order: a large body inserted first (a terrain) ends up widening
    /// many subtrees. The rebuild splits each node at the median of its leaves' centres along the widest
    /// axis, and first sets apart a leaf covering half the node's surface or more. Deterministic: the result
    /// depends on the leaves only, never on how they were inserted.
    void rebuild();

    /// Leaves reinserted by update() since the last rebuild.
    [[nodiscard]] size_t reinsertionsSinceRebuild() const noexcept { return reinsertions_; }

private:
    struct Node {
        cyskalyr::DAabb bounds{}; // CySkalyr's box: the queries test it without converting
        BodyId bodyId = BodyId::invalid();
        int32_t parent = kNullNode;
        int32_t left = kNullNode;
        int32_t right = kNullNode;
        int32_t height = -1; // -1 means free
        int32_t nextFree = kNullNode;
        uint8_t inactive = 0; // leaves of the dynamic layer: 1 while the body sleeps

        [[nodiscard]] bool isLeaf() const noexcept { return left == kNullNode; }
    };

    /// The walk of queryRayClosest and queryBoxCastClosest. meets(box): the interval in which the ray, or the moving
    /// box, is over that box.
    template <typename Meets>
    void walkClosest(
        double maxT,
        Meets&& meets,
        FunctionRef<double(BodyId, double tMin)> callback) const;

    int32_t allocateNode();
    void freeNode(int32_t nodeId);
    void insertLeaf(int32_t leaf);
    void removeLeaf(int32_t leaf);
    void widenAncestors(int32_t leaf);
    int32_t balance(int32_t nodeA);
    /// A leaf as the top-down build sees it: copied once, then partitioned in place (no node indirection).
    struct BuildLeaf {
        cyskalyr::DAabb bounds{};
        double area = 0.0;
        int32_t leaf = kNullNode;
    };
    int32_t buildRange(BuildLeaf* leaves, size_t count, int depth);

    std::vector<Node> nodes_;
    int32_t root_ = kNullNode;
    int32_t freeList_ = kNullNode;
    size_t leafCount_ = 0;
    size_t reinsertions_ = 0;
    std::vector<BuildLeaf> buildScratch_;
};

/// Multi-layer Broad-Phase separating Static, Dynamic, QueryOnly, and Visibility trees.
class MultiLayerBroadPhase {
public:
    void insert(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds);
    /// enlargeOnly: a dynamic proxy that left its fat bounds is enlarged in place (Dbvt::enlarge) instead of
    /// reinserted; for a step whose dynamic tree will be rebuilt anyway (dynamicRebuildDue).
    void update(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds, const cyskalyr::DVec3& displacement = cyskalyr::DVec3::zero(),
                bool enlargeOnly = false);
    /// True when rebuildDynamicTree() will rebuild once `pendingUpdates` more dynamic proxies have left their fat
    /// bounds (and nothing else changed): at least one leaf in `leavesPerChange` changed since the last rebuild.
    [[nodiscard]] bool dynamicRebuildDue(size_t pendingUpdates, size_t leavesPerChange = 8) const noexcept;
    void remove(BroadPhaseLayer layer, BodyId id);
    void clear();

    /// Read-only, safe from several threads: false when update(layer, id, bounds, ...) would change nothing
    /// (the proxy exists in that layer and `bounds` still fits its fat bounds).
    [[nodiscard]] bool needsUpdate(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds) const noexcept;

    /// For PhysicsWorld::saveState: the proxies with their fat bounds, which say which pairs exist, and the pairs of the
    /// last search with what changed since. Not the shape of the trees, on which no pair depends.
    void saveState(StateWriter& out) const;
    /// Checks the state of a world of `slotCount` body slots, or takes it (`apply`, after a check that went well): only
    /// the proxies that differ are touched.
    bool readState(StateReader& in, uint32_t slotCount, bool apply);

    /// The fat bounds of the proxy of a body; an empty box when it has none.
    [[nodiscard]] cyskalyr::DAabb fatBounds(BodyId id) const noexcept {
        const ProxyEntry* const proxy = findProxy(id);
        return proxy != nullptr ? trees_[static_cast<size_t>(proxy->layer)].fatBounds(proxy->proxyId) : cyskalyr::DAabb::empty();
    }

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

    /// Closest-first ray walk over the layers of the mask (Dbvt::queryRayClosest): `callback` returns the
    /// best hit distance so far, and nodes entering beyond it are skipped in every layer.
    void queryRayClosest(
        BroadPhaseLayerMask layerMask,
        const cyskalyr::DVec3& origin,
        const cyskalyr::DVec3& dir,
        double maxT,
        FunctionRef<double(BodyId, double tMin)> callback) const;

    /// Dbvt::queryBoxCastClosest over the layers of the mask.
    void queryBoxCastClosest(
        BroadPhaseLayerMask layerMask,
        const cyskalyr::DAabb& box,
        const cyskalyr::DVec3& displacement,
        double maxFraction,
        FunctionRef<double(BodyId, double tMin)> callback) const;

    /// Computes deterministically sorted overlapping pairs (Dynamic vs Dynamic + Dynamic vs Static).
    /// Inactive (sleeping) dynamic proxies do not query the static tree and inactive-vs-inactive dynamic pairs
    /// are skipped (the narrow phase would discard them anyway); the output stays canonically sorted.
    ///
    /// The result of the previous call is kept: a pair whose two proxies kept their fat bounds and their
    /// activity cannot change, so only the proxies inserted, removed, reinserted (update() left their fat bounds)
    /// or switched between active and inactive since then are queried again (Box2D's move buffer). When many
    /// changed, every active proxy is queried, in fixed chunks of dynamic proxies (in parallel with a job
    /// system), each sorted on its own, then merged pairwise. Both searches give the same sorted set, for any
    /// worker count.
    void computeOverlappingPairs(std::vector<BroadPhasePair>& outPairs, IJobSystem* jobs = nullptr);

    /// One byte per pair of the last computeOverlappingPairs result (same order), kept with the pair from step
    /// to step while it lasts and 0 for a new pair: the narrow phase stores its separating-axis cache there.
    [[nodiscard]] uint32_t* pairCacheData() noexcept { return pairCache_.data(); }

    /// Rebuilds the trees of the non-dynamic layers (Static, QueryOnly, Visibility) that changed enough
    /// since their last rebuild: one insertion or removal in eight leaves, or any change with `force`.
    /// Query results do not change, only their speed. Returns true when a tree was rebuilt.
    bool optimize(bool force = false);

    /// Rebuilds the dynamic tree top-down once one leaf in eight was reinserted, inserted or removed since
    /// the last rebuild (moving bodies leave their fat bounds and are reinserted one by one, which degrades
    /// the tree: on a falling pile of 10,000 bodies the pair queries took three times longer). The pairs are
    /// sorted, so their order does not depend on the tree.
    void rebuildDynamicTree();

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
        /// Index into dynamicProxies_ (Dynamic layer only): O(1) swap-remove instead of std::find.
        uint32_t dynamicIndex = 0xFFFFFFFFu;
        bool active = true;
    };
    /// Dense copy of the dynamic layer's proxies, walked by the pair search without hashing.
    struct DynamicProxy {
        BodyId id = BodyId::invalid();
        int32_t proxyId = Dbvt::kNullNode;
        bool active = true;
    };

    void insertFat(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& fatBounds);
    void collectPairsOfRange(size_t begin, size_t end, std::vector<BroadPhasePair>& out) const;
    void computeAllPairs(IJobSystem* jobs);
    void computeAllPairsInto(std::vector<BroadPhasePair>& outPairs, IJobSystem* jobs);
    void updateChangedPairs();
    /// Records that the pairs of the body slot of `id` may have changed (layers Dynamic and Static only, once pairs
    /// are tracked).
    void markPairsDirty(BodyId id);

    std::array<Dbvt, static_cast<size_t>(BroadPhaseLayer::Count)> trees_;
    /// Insertions and removals since the tree was last rebuilt, per layer.
    std::array<size_t, static_cast<size_t>(BroadPhaseLayer::Count)> changesSinceRebuild_{};
    /// Indexed by body slot (BodyId::index); a slot holds the proxy of the id with its generation (0: none).
    struct ProxySlot {
        ProxyEntry entry{};
        uint32_t generation = 0;
    };
    std::vector<ProxySlot> proxies_;
    [[nodiscard]] ProxyEntry* findProxy(BodyId id) noexcept {
        return (id.index < proxies_.size() && id.generation != 0 && proxies_[id.index].generation == id.generation)
            ? &proxies_[id.index].entry : nullptr;
    }
    [[nodiscard]] const ProxyEntry* findProxy(BodyId id) const noexcept {
        return (id.index < proxies_.size() && id.generation != 0 && proxies_[id.index].generation == id.generation)
            ? &proxies_[id.index].entry : nullptr;
    }
    std::vector<DynamicProxy> dynamicProxies_;
    uint32_t inactiveDynamicCount_ = 0;

    // Pair search scratch (kept between steps: steady state allocates nothing).
    mutable std::vector<std::vector<BroadPhasePair>> chunkPairs_;
    mutable std::vector<BroadPhasePair> mergeScratch_;
    mutable std::vector<size_t> runBounds_;

    // Persistent pairs: the last result, and the proxies changed since. The changes are kept by body slot, not by
    // BodyId: between two searches a slot may go from one body to another, and it is the one there at the time of
    // the search whose pairs are wanted.
    std::vector<BroadPhasePair> pairs_;
    std::vector<uint32_t> pairCache_;
    std::vector<BroadPhasePair> freshPairs_;
    std::vector<BroadPhasePair> oldPairs_;
    std::vector<uint32_t> oldCache_;
    std::vector<uint32_t> cacheScratch_;
    std::vector<uint8_t> pairDirty_;
    std::vector<uint32_t> pairDirtyList_;
    /// Set by the first computeOverlappingPairs: a broad phase that never searches pairs tracks nothing.
    bool trackPairs_ = false;
};

} // namespace cyphys
