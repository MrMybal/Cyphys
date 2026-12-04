#pragma once

#include "cyphys/collision/Shape.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/cook/ConvexCooker.h"
#include "cyphys/core/Status.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>
#include "cyphys/systems/SkeletalPhysics.h"

#include <cyprisme/core/Types.h>
#include <cyprisme/runtime/Asset.h>
#include <cyprisme/runtime/DynamicRefit.h>
#include <cyprisme/runtime/GeometryExtract.h>

#include <cyskalyr/linear/Mat4.h>
#include <cyskalyr/linear/Vec3.h>

#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace cyphys::bridge {

/// Canonical FourCC identifiers for `.cyphys` blobs stored inside `.cyprisme` `UserChunks`.
inline constexpr uint32_t kCyphysSimpleChunkFourCC = cyprisme::makeFourCC('C', 'P', 'H', 'S');
inline constexpr uint32_t kCyphysComplexChunkFourCC = cyprisme::makeFourCC('C', 'P', 'H', 'C');
inline constexpr uint32_t kCyphysVisibilityChunkFourCC = cyprisme::makeFourCC('C', 'P', 'H', 'V');

/// Cyprisme (since 0.4) and Cyphys share Cyngine's frame and unit (+X forward, +Y right, +Z up, cm): nothing is
/// converted. These only change the type (CySkalyr's DVec3 <-> Cyphys' cyskalyr::DVec3) until Cyphys' public API
/// uses CySkalyr's types.
[[nodiscard]] inline cyskalyr::DVec3 toCyphysWorldPos(const cyskalyr::DVec3& p) noexcept {
    return p;
}

[[nodiscard]] inline cyskalyr::DVec3 toCyprismeWorldPos(const cyskalyr::DVec3& p) noexcept {
    return p;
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

enum class SkeletalBoneShapeMode : uint8_t {
    /// Fits an oriented CapsuleShape to each bone's weighted vertices (fast, smooth ragdoll/hitboxes).
    FittedCapsule = 0,
    /// Cooks a tight per-bone ConvexHullShape via Quickhull from vertices weighted to that bone.
    PerBoneConvexHull = 1,
};

struct CyprismeSkeletalCookOptions {
    SkeletalBoneShapeMode shapeMode = SkeletalBoneShapeMode::FittedCapsule;
    /// Minimum normalized skin weight [0..1] for a vertex to contribute to a bone's collision hull/capsule.
    float minBoneWeight = 0.25f;
    float fallbackBoneRadius = 8.0f;       // cm
    float fallbackBoneHalfHeight = 12.0f;  // cm
    float totalCharacterMass = 75.0f;
    float defaultSwingLimitRad = 0.7f;
    float defaultTwistLimitRad = 0.45f;
    /// Maximum relative spread between the three axis scales of a bind matrix (uniform scale is
    /// supported and baked into shapes/offsets/anchors; non-uniform scale is rejected).
    float nonUniformScaleTolerance = 1e-3f;
    cook::ConvexCookParams convexParams{};
};

/// Automatically builds a `SkeletalPhysicsAsset` (per-bone Capsules or ConvexHulls + ConeTwist joint hierarchy)
/// directly from `cyprisme::CyprismeAsset::skeletal` and resident skinned vertex streams.
///
/// Scale: bind matrices are composed exactly (full 4x4), so uniform scale anywhere in the hierarchy
/// (e.g. a rig authored in centimetres under a 0.01 root) is supported: `bindWorldTransform`, shape
/// dimensions, `shapeLocalOffset` and joint anchors are all expressed in world units, in the
/// UNSCALED bone frames used by the physics bodies. Non-uniform (beyond `nonUniformScaleTolerance`),
/// mirrored or degenerate bind matrices and cyclic parent hierarchies return InvalidArgument.
///
/// Joint anchor convention (must match SkeletalPhysicsInstance's drive):
///   - `parentAnchor.position` = child pivot in the parent's bone frame at bind pose,
///   - `parentAnchor.rotation` = R_bind = parentBind.rotation^-1 * childBind.rotation,
///   - `childAnchor` = identity,
/// i.e. both joint frames coincide at bind pose and the cone/twist limits are centred on the bind
/// pose. For an animation pose with qRel = qParent^-1 * qChild, the angular drive target is
///   target = parentAnchor.rotation^-1 * qRel * childAnchor.rotation,
/// which is identity for the bind pose (a rig driven with its bind pose stays put).
[[nodiscard]] Result<SkeletalPhysicsAsset> cookSkeletalPhysicsFromCyprisme(
    const cyprisme::CyprismeAsset& asset,
    const CyprismeSkeletalCookOptions& options = {});

/// Cooks a deformable `TriangleMeshShape` from one Cyprisme meshlet page whose vertex `i` is page
/// vertex `i` (the layout required by `refitDeformableMeshFromCyprismePage`). Meshlet ranges and
/// indices are validated (CorruptData on out-of-range references).
[[nodiscard]] Result<std::shared_ptr<TriangleMeshShape>> cookDeformableMeshFromCyprismePage(
    const cyprisme::CyprismeAsset& asset,
    const cyprisme::MeshletPageData& page,
    const cook::BvhCookParams& params = {});

/// Evaluates CPU linear-blend skinning via `cyprisme::evaluatePageSkinning` directly into
/// `scratchCyphys` and refits `targetMesh` BVH4/BVH8 in place (zero allocations once `scratchCyphys`
/// is sized). `targetMesh` must come from `cookDeformableMeshFromCyprismePage` (same vertex order and
/// count as the page); otherwise a descriptive InvalidArgument status is returned.
[[nodiscard]] Status tryRefitDeformableMeshFromCyprismePage(
    const cyprisme::CyprismeAsset& asset,
    const cyprisme::MeshletPageData& page,
    std::span<const cyskalyr::Mat4> boneSkinMatrices,
    TriangleMeshShape& targetMesh,
    std::vector<cyskalyr::Vec3>& scratchCyphys);

/// Boolean convenience wrapper over `tryRefitDeformableMeshFromCyprismePage`.
/// `scratchDeformed` is no longer used (kept for source compatibility).
[[nodiscard]] bool refitDeformableMeshFromCyprismePage(
    const cyprisme::CyprismeAsset& asset,
    const cyprisme::MeshletPageData& page,
    std::span<const cyskalyr::Mat4> boneSkinMatrices,
    TriangleMeshShape& targetMesh,
    std::vector<cyskalyr::Vec3>& scratchDeformed,
    std::vector<cyskalyr::Vec3>& scratchCyphys);

} // namespace cyphys::bridge
