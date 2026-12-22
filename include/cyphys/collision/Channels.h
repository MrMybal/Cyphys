#pragma once

#include <cstdint>

namespace cyphys {

enum class CollisionChannel : uint8_t {
    WorldStatic = 0,
    WorldDynamic = 1,
    Pawn = 2,
    Vehicle = 3,
    Visibility = 4,
    Camera = 5,
    Custom0 = 6,
    Custom1 = 7,
    Custom2 = 8,
    Custom3 = 9,
    Custom4 = 10,
    Custom5 = 11,
    Custom6 = 12,
    Custom7 = 13,
    Custom8 = 14,
    Custom9 = 15,
    Custom10 = 16,
    Custom11 = 17,
    Custom12 = 18,
    Custom13 = 19,
    Custom14 = 20,
    Custom15 = 21,
    Custom16 = 22,
    Custom17 = 23,
    Custom18 = 24,
    Custom19 = 25,
    Custom20 = 26,
    Custom21 = 27,
    Custom22 = 28,
    Custom23 = 29,
    Custom24 = 30,
    Custom25 = 31,
};

using CollisionMask = uint32_t;

[[nodiscard]] constexpr CollisionMask channelBit(CollisionChannel ch) noexcept {
    return 1u << static_cast<uint32_t>(ch);
}

inline constexpr CollisionMask kAllChannelsMask = 0xFFFFFFFFu;
inline constexpr CollisionMask kNoChannelsMask = 0u;

enum class CollisionResponse : uint8_t {
    Ignore = 0,
    Overlap = 1,
    Block = 2,
};

struct CollisionFilter {
    CollisionChannel channel = CollisionChannel::WorldDynamic;
    CollisionMask blockMask = kAllChannelsMask;
    CollisionMask overlapMask = kNoChannelsMask;

    [[nodiscard]] constexpr CollisionResponse responseTo(CollisionChannel other) const noexcept {
        const CollisionMask bit = channelBit(other);
        if ((blockMask & bit) != 0) {
            return CollisionResponse::Block;
        }
        if ((overlapMask & bit) != 0) {
            return CollisionResponse::Overlap;
        }
        return CollisionResponse::Ignore;
    }

    [[nodiscard]] static constexpr CollisionResponse evaluatePair(
        const CollisionFilter& a,
        const CollisionFilter& b) noexcept {
        const auto ra = a.responseTo(b.channel);
        const auto rb = b.responseTo(a.channel);
        // Most permissive/weakest response wins (Ignore < Overlap < Block), matching Unreal semantics.
        if (ra == CollisionResponse::Ignore || rb == CollisionResponse::Ignore) {
            return CollisionResponse::Ignore;
        }
        if (ra == CollisionResponse::Overlap || rb == CollisionResponse::Overlap) {
            return CollisionResponse::Overlap;
        }
        return CollisionResponse::Block;
    }
};

/// Which shape of a body a query looks at. A body without that shape is not there for the query.
enum class QueryComplexity : uint8_t {
    Simple = 0,     ///< the simple shape
    Complex = 1,    ///< the complex shape, or else the simple one
    Visibility = 2, ///< the visibility shape, or else one flagged for visibility
    Any = 3,        ///< complex, simple, or else visibility: also what only blocks the view (picking, tools)
    Contact = 4,    ///< the simple shape, or else the complex one: what the contacts between bodies use
};

enum class BroadPhaseLayer : uint8_t {
    Static = 0,
    Dynamic = 1,
    QueryOnly = 2,
    Visibility = 3,
    Count = 4,
};

using BroadPhaseLayerMask = uint8_t;

[[nodiscard]] constexpr BroadPhaseLayerMask layerBit(BroadPhaseLayer layer) noexcept {
    return static_cast<BroadPhaseLayerMask>(1u << static_cast<uint8_t>(layer));
}

inline constexpr BroadPhaseLayerMask kAllBroadPhaseLayers = 0x0Fu;

} // namespace cyphys
