#pragma once

#include "cyphys/collision/BroadPhase.h"
#include "cyphys/collision/Channels.h"
#include "cyphys/collision/Shape.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <shared_mutex>
#include <unordered_map>
#include <vector>

namespace cyphys {

using AlphaTestCallback = std::function<bool(BodyId bodyId, uint32_t triIndex, uint16_t materialSlotId, float u, float v)>;

/// Optional per-body rejection predicate for queries (return true to skip the body).
using QueryIgnoreFn = bool (*)(const void* user, BodyId id);

struct QueryFilter {
    QueryComplexity complexity = QueryComplexity::Simple;
    CollisionFilter filter{CollisionChannel::Visibility, kAllChannelsMask, kNoChannelsMask};
    BroadPhaseLayerMask layerMask = kAllBroadPhaseLayers;
    BodyId ignoreBody = BodyId::invalid();
    /// Bodies for which ignoreFn(ignoreUser, id) returns true are skipped (evaluated under the query lock,
    /// must not call back into SceneQueries).
    QueryIgnoreFn ignoreFn = nullptr;
    const void* ignoreUser = nullptr;
    /// Raycasts and shape casts skip trigger bodies (BodyDesc::isTrigger or ShapeFlag_Trigger) unless set.
    /// Overlap queries always report triggers.
    bool includeTriggers = false;
    CpuBackend simdBackend = CpuBackend::automatic;
    AlphaTestCallback alphaTest;
};

struct RaycastHit {
    BodyId bodyId = BodyId::invalid();
    cyskalyr::DVec3 position = cyskalyr::DVec3::zero();
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    float distance = 0.0f;
    /// Leaf feature: triangle index (mesh / heightfield), face index (hull), 0 for primitives.
    uint32_t subIndex = 0;
    /// CompoundShape child index, 0xFFFFFFFF when the hit shape is not a compound.
    uint32_t childIndex = 0xFFFFFFFFu;
    uint16_t materialSlotId = 0;
    float uvU = 0.0f;
    float uvV = 0.0f;
};

struct ShapeCastHit {
    BodyId bodyId = BodyId::invalid();
    /// Contact point on the target surface at the time of impact.
    cyskalyr::DVec3 position = cyskalyr::DVec3::zero();
    /// Target surface normal at the time of impact, pointing toward the cast shape (opposes the motion).
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    /// Time of impact as a fraction of maxDistance (0 = initially overlapping / touching while approaching).
    float fraction = 1.0f;
    uint32_t subIndex = 0;
    uint32_t childIndex = 0xFFFFFFFFu;
    /// Of the triangle met, of a mesh or a height field; 0 for the other shapes.
    uint16_t materialSlotId = 0;
};

struct OverlapHit {
    BodyId bodyId = BodyId::invalid();
    uint32_t subIndex = 0;
    uint32_t childIndex = 0xFFFFFFFFu;
};

/// Body proxy record used by SceneQueries (supports separate Simple, Complex, and Visibility shapes).
struct QueryBodyEntry {
    BodyId bodyId = BodyId::invalid();
    cyskalyr::WorldRigidTransform transform = cyskalyr::WorldRigidTransform::identity();
    CollisionFilter filter{};
    BroadPhaseLayer layer = BroadPhaseLayer::Static;
    std::shared_ptr<const Shape> simpleShape;
    std::shared_ptr<const Shape> complexShape;
    std::shared_ptr<const Shape> visibilityShape;
    /// Body-level trigger flag (BodyDesc::isTrigger).
    bool isTrigger = false;
};

/// Scene query front-end (raycast / shapeCast / overlap) over a multi-layer broad phase.
///
/// Thread safety: every const query takes a shared (reader) lock internally, so any number of threads may
/// query concurrently. Mutations (upsertBody / updateBodyTransform / removeBody / clear) do NOT lock: the
/// owner must hold the exclusive lock returned by lockForWrite() around them (PhysicsWorld does so around
/// its proxy synchronisation), e.g.
///     { auto lock = queries.lockForWrite(); queries.upsertBody(entry); }
/// Queries issued from inside step() while no write lock is held (CCD shape casts) are fine. Query callbacks
/// (alpha test) must not call back into the same SceneQueries.
class SceneQueries {
public:
    SceneQueries() = default;
    SceneQueries(const SceneQueries&) = delete;
    SceneQueries& operator=(const SceneQueries&) = delete;

    /// Exclusive lock to hold while mutating this object (see class comment).
    [[nodiscard]] std::unique_lock<std::shared_mutex> lockForWrite() const {
        return std::unique_lock<std::shared_mutex>(mutex_);
    }

    /// Inserts or updates a body. When the shapes are unchanged only transform / filter / layer / bounds are
    /// updated (no shared_ptr copies). Caller holds lockForWrite().
    void upsertBody(const QueryBodyEntry& entry);
    /// MultiLayerBroadPhase::optimize on the query trees. Caller must hold lockForWrite().
    bool optimizeBroadPhase(bool force) { return broadPhase_.optimize(force); }
    /// Fast path: moves an existing body (shapes, filter and layer unchanged). Returns false if unknown.
    /// enlargeOnly: a dynamic body that left its fat bounds is enlarged in place instead of reinserted (see
    /// MultiLayerBroadPhase::update), for a dynamic tree rebuilt right after. Caller holds lockForWrite().
    /// predictedDisplacement stretches the fat bounds like the pair tree's (fewer reinsertions for moving bodies).
    bool updateBodyTransform(BodyId id, const cyskalyr::WorldRigidTransform& transform, bool enlargeOnly = false,
                             const cyskalyr::DVec3& predictedDisplacement = cyskalyr::DVec3::zero());
    /// MultiLayerBroadPhase::dynamicRebuildDue / rebuildDynamicTree on the query trees (the dynamic layer is
    /// otherwise only updated incrementally). Caller holds lockForWrite() to rebuild.
    [[nodiscard]] bool dynamicRebuildDue(size_t pendingUpdates, size_t leavesPerChange = 8) const noexcept {
        return broadPhase_.dynamicRebuildDue(pendingUpdates, leavesPerChange);
    }
    void rebuildDynamicTree() { broadPhase_.rebuildDynamicTree(); }

    enum class StagedTransform : uint8_t { Done, NeedsTreeUpdate, UnknownBody };
    /// First half of updateBodyTransform, safe from several threads for distinct bodies (caller holds
    /// lockForWrite()): stores the transform and tells whether the query tree still has to be updated
    /// (then call updateBodyTransform, from one thread) or the body is unknown (upsertBody).
    [[nodiscard]] StagedTransform stageBodyTransform(BodyId id, const cyskalyr::WorldRigidTransform& transform);
    /// Caller holds lockForWrite().
    void removeBody(BodyId id);
    /// Caller holds lockForWrite().
    void clear();

    [[nodiscard]] bool raycast(
        const cyskalyr::DVec3& origin,
        const cyskalyr::Vec3& direction,
        float maxDistance,
        const QueryFilter& queryFilter,
        RaycastHit& outHit) const;

    void raycastAll(
        const cyskalyr::DVec3& origin,
        const cyskalyr::Vec3& direction,
        float maxDistance,
        const QueryFilter& queryFilter,
        std::vector<RaycastHit>& outHits) const;

    /// Sweeps a convex shape (or a compound of convex shapes) along direction * maxDistance using
    /// conservative advancement on exact GJK distances (no fixed step count: thin walls cannot be tunnelled)
    /// and reports the earliest impact. Only Block responses are reported (Overlap responses and trigger
    /// shapes are ignored, since CCD relies on shape casts).
    [[nodiscard]] bool shapeCast(
        const Shape& castShape,
        const cyskalyr::WorldRigidTransform& startTransform,
        const cyskalyr::Vec3& direction,
        float maxDistance,
        const QueryFilter& queryFilter,
        ShapeCastHit& outHit) const;

    /// Every body a shape of any kind touches where it is placed, one hit per body, in the order of their ids. A mesh
    /// and a height field, as the query or as a body, are surfaces: what is inside a closed mesh does not touch it.
    void overlap(
        const Shape& queryShape,
        const cyskalyr::WorldRigidTransform& transform,
        const QueryFilter& queryFilter,
        std::vector<OverlapHit>& outHits) const;

    /// Broad-phase AABB candidate query under the shared (reader) lock, safe against a concurrent step().
    /// The callback runs under the lock and must not call back into SceneQueries. Candidates come in tree order,
    /// which changes when the tree is rebuilt: sort them when the order matters.
    void queryAabb(BroadPhaseLayerMask layerMask, const cyskalyr::DAabb& box, FunctionRef<void(BodyId)> callback) const;

    /// Not synchronised: only use while no other thread mutates the scene (prefer queryAabb()).
    [[nodiscard]] const MultiLayerBroadPhase& broadPhase() const noexcept { return broadPhase_; }

private:
    [[nodiscard]] const Shape* selectShape(const QueryBodyEntry& entry, QueryComplexity complexity) const noexcept;

    [[nodiscard]] QueryBodyEntry* findEntry(BodyId id) noexcept {
        return (id.index < entries_.size() && entries_[id.index].bodyId == id) ? &entries_[id.index] : nullptr;
    }
    [[nodiscard]] const QueryBodyEntry* findEntry(BodyId id) const noexcept {
        return (id.index < entries_.size() && entries_[id.index].bodyId == id) ? &entries_[id.index] : nullptr;
    }

    mutable std::shared_mutex mutex_;
    MultiLayerBroadPhase broadPhase_;
    /// Indexed by body slot (BodyId::index); a slot holds an entry when its bodyId is the queried id.
    std::vector<QueryBodyEntry> entries_;
};

} // namespace cyphys
