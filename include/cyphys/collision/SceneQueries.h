#pragma once

#include "cyphys/collision/BroadPhase.h"
#include "cyphys/collision/Channels.h"
#include "cyphys/collision/Shape.h"
#include "cyphys/math/Lwc.h"

#include <cstdint>
#include <functional>
#include <memory>
#include <unordered_map>
#include <vector>

namespace cyphys {

using AlphaTestCallback = std::function<bool(BodyId bodyId, uint32_t triIndex, uint16_t materialSlotId, float u, float v)>;

struct QueryFilter {
    QueryComplexity complexity = QueryComplexity::Simple;
    CollisionFilter filter{CollisionChannel::Visibility, kAllChannelsMask, kNoChannelsMask};
    BroadPhaseLayerMask layerMask = kAllBroadPhaseLayers;
    BodyId ignoreBody = BodyId::invalid();
    CpuBackend simdBackend = CpuBackend::automatic;
    AlphaTestCallback alphaTest;
};

struct RaycastHit {
    BodyId bodyId = BodyId::invalid();
    WorldPos position = WorldPos::zero();
    Vec3 normal = Vec3::unitY();
    float distance = 0.0f;
    uint32_t subIndex = 0;
    uint16_t materialSlotId = 0;
    float uvU = 0.0f;
    float uvV = 0.0f;
};

struct ShapeCastHit {
    BodyId bodyId = BodyId::invalid();
    WorldPos position = WorldPos::zero();
    Vec3 normal = Vec3::unitY();
    float fraction = 1.0f;
    uint32_t subIndex = 0;
};

struct OverlapHit {
    BodyId bodyId = BodyId::invalid();
    uint32_t subIndex = 0;
};

/// Body proxy record used by SceneQueries (supports separate Simple, Complex, and Visibility shapes).
struct QueryBodyEntry {
    BodyId bodyId = BodyId::invalid();
    WorldTransform transform = WorldTransform::identity();
    CollisionFilter filter{};
    BroadPhaseLayer layer = BroadPhaseLayer::Static;
    std::shared_ptr<const Shape> simpleShape;
    std::shared_ptr<const Shape> complexShape;
    std::shared_ptr<const Shape> visibilityShape;
};

class SceneQueries {
public:
    void upsertBody(const QueryBodyEntry& entry);
    void removeBody(BodyId id);
    void clear();

    [[nodiscard]] bool raycast(
        const WorldPos& origin,
        const Vec3& direction,
        float maxDistance,
        const QueryFilter& queryFilter,
        RaycastHit& outHit) const;

    void raycastAll(
        const WorldPos& origin,
        const Vec3& direction,
        float maxDistance,
        const QueryFilter& queryFilter,
        std::vector<RaycastHit>& outHits) const;

    [[nodiscard]] bool shapeCast(
        const Shape& castShape,
        const WorldTransform& startTransform,
        const Vec3& direction,
        float maxDistance,
        const QueryFilter& queryFilter,
        ShapeCastHit& outHit) const;

    void overlap(
        const Shape& queryShape,
        const WorldTransform& transform,
        const QueryFilter& queryFilter,
        std::vector<OverlapHit>& outHits) const;

    [[nodiscard]] const MultiLayerBroadPhase& broadPhase() const noexcept { return broadPhase_; }

private:
    [[nodiscard]] const Shape* selectShape(const QueryBodyEntry& entry, QueryComplexity complexity) const noexcept;

    MultiLayerBroadPhase broadPhase_;
    std::unordered_map<uint64_t, QueryBodyEntry> entries_;
};

} // namespace cyphys
