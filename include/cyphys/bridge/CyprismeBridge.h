#pragma once

#include "cyphys/collision/Shape.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/cook/ConvexCooker.h"
#include "cyphys/core/Status.h"
#include "cyphys/math/Lwc.h"

#include <cyprisme/core/Types.h>
#include <cyprisme/math/Lwc.h>
#include <cyprisme/runtime/Asset.h>
#include <cyprisme/runtime/GeometryExtract.h>

#include <cstdint>
#include <memory>

namespace cyphys::bridge {

/// Canonical FourCC identifiers for `.cyphys` blobs stored inside `.cyprisme` `UserChunks`.
inline constexpr uint32_t kCyphysSimpleChunkFourCC = cyprisme::makeFourCC('C', 'P', 'H', 'S');
inline constexpr uint32_t kCyphysComplexChunkFourCC = cyprisme::makeFourCC('C', 'P', 'H', 'C');
inline constexpr uint32_t kCyphysVisibilityChunkFourCC = cyprisme::makeFourCC('C', 'P', 'H', 'V');

/// LWC double3 interop helpers between Cyprisme and Cyphys.
[[nodiscard]] inline WorldPos toCyphysWorldPos(const cyprisme::WorldPos& p) noexcept {
    return WorldPos{p.x, p.y, p.z};
}

[[nodiscard]] inline cyprisme::WorldPos toCyprismeWorldPos(const WorldPos& p) noexcept {
    return cyprisme::WorldPos{p.x, p.y, p.z};
}

[[nodiscard]] inline uint8_t toCyphysSurfaceFlags(cyprisme::SurfaceFlags sf) noexcept {
    uint8_t out = 0u;
    if (cyprisme::hasFlag(sf, cyprisme::SurfaceFlags::Opaque)) out |= TriangleSurfaceFlag_Opaque;
    if (cyprisme::hasFlag(sf, cyprisme::SurfaceFlags::AlphaTested)) out |= TriangleSurfaceFlag_AlphaTested;
    if (cyprisme::hasFlag(sf, cyprisme::SurfaceFlags::DoubleSided)) out |= TriangleSurfaceFlag_DoubleSided;
    if (cyprisme::hasFlag(sf, cyprisme::SurfaceFlags::BlocksCollision)) out |= TriangleSurfaceFlag_BlocksCollision;
    if (cyprisme::hasFlag(sf, cyprisme::SurfaceFlags::BlocksVisibility)) out |= TriangleSurfaceFlag_BlocksVisibility;
    return out;
}

struct CyprismeSimpleCookOptions {
    cyprisme::CollisionExtractOptions extractOptions{};
    /// If true, uses convex decomposition into a CompoundShape when mesh has > 1 convex part; else single Quickhull.
    bool useConvexDecomposition = false;
    cook::ConvexCookParams convexParams{};
    cook::ConvexDecompositionParams decompParams{};
};

struct CyprismeComplexCookOptions {
    cyprisme::CollisionExtractOptions extractOptions{};
    cook::BvhCookParams bvhParams{};
};

struct CyprismeVisibilityCookOptions {
    cyprisme::VisibilityExtractOptions extractOptions{};
    cook::BvhCookParams bvhParams{};
};

struct CyprismeAssetCookOptions {
    bool cookSimple = true;
    bool cookComplex = true;
    bool cookVisibility = true;
    /// If true, attempts to load pre-cooked `.cyphys` blobs from `asset.userChunks` before cooking from geometry.
    bool preferEmbeddedUserChunks = true;
    CyprismeSimpleCookOptions simple{};
    CyprismeComplexCookOptions complex{};
    CyprismeVisibilityCookOptions visibility{};
};

struct CookedCyprismePhysics {
    std::shared_ptr<Shape> simpleShape;
    std::shared_ptr<TriangleMeshShape> complexShape;
    std::shared_ptr<TriangleMeshShape> visibilityShape;
    bool loadedFromUserChunks = false;
};

/// Extracts collision geometry via `cyprisme::extractCollisionSource` and cooks Simple Collision (ConvexHull or Compound).
[[nodiscard]] Result<std::shared_ptr<Shape>> cookSimpleFromCyprisme(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeSimpleCookOptions& options = {});

/// Extracts collision geometry via `cyprisme::extractCollisionSource` and cooks Complex Collision (BVH4/BVH8 + active edges).
[[nodiscard]] Result<std::shared_ptr<TriangleMeshShape>> cookComplexFromCyprisme(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeComplexCookOptions& options = {});

/// Extracts visibility geometry via `cyprisme::extractVisibilityGeometry` (with SurfaceFlags & AlphaTest UV0s) and cooks BVH4/BVH8.
[[nodiscard]] Result<std::shared_ptr<TriangleMeshShape>> cookVisibilityFromCyprisme(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeVisibilityCookOptions& options = {});

/// Full convenience pipeline: reads pre-cooked UserChunks if available (when preferred), otherwise cooks Simple/Complex/Visibility.
[[nodiscard]] Result<CookedCyprismePhysics> cookAssetPhysics(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeAssetCookOptions& options = {});

/// Writes serialized `.cyphys` blobs into `asset.userChunks` (`CPHS` / `CPHC` / `CPHV`), replacing any existing Cyphys chunks.
[[nodiscard]] Status writeShapesToUserChunks(
    cyprisme::CyprismeAsset& asset,
    const CookedCyprismePhysics& cooked);

/// Reads and deserializes `.cyphys` blobs directly from `asset.userChunks` (zero render page decoding needed!).
[[nodiscard]] Result<CookedCyprismePhysics> readShapesFromUserChunks(
    const cyprisme::CyprismeAsset& asset);

} // namespace cyphys::bridge
