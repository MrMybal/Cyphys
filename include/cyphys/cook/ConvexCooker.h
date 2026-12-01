#pragma once

#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/ConvexHullShape.h"
#include "cyphys/core/Status.h"

#include <cstdint>
#include <memory>
#include <vector>

namespace cyphys::cook {

struct ConvexCookParams {
    uint32_t maxVertices = 256;
    /// Absolute weld radius, cm, capped at 0.1% of the point-cloud extent (so small hulls are never collapsed).
    float weldEpsilon = 1e-2f;
    /// Absolute "outside" distance a point needs to extend the hull, capped at 0.1% of the extent and
    /// floored at round-off level (1e-7 of the extent / 1 ulp of the largest coordinate). cm.
    float planeEpsilon = 1e-2f;
    /// Merges adjacent coplanar triangular faces into clean convex polygons (fewer faces, cleaner SAT clipping).
    bool mergeCoplanarFaces = true;
    /// Cosine threshold for merging adjacent face normals (default ~1.8 degrees).
    float coplanarNormalCos = 0.9995f;
};

/// Deterministic 3D Quickhull + exact volume/centerOfMass/inertia calculation (Mirtich signed tetrahedra).
/// All tolerances (weld, plane, degeneracy, area) are relative to the point-cloud extent, so tiny hulls
/// (e.g. 5 cm) keep exact mass properties. The produced triangle hull is always closed (every edge is
/// shared by exactly two faces; verified before returning): an apex whose horizon would be degenerate
/// is skipped instead of leaving a hole. Coplanar inputs fail with InvalidArgument ("Coplanar ...").
[[nodiscard]] Result<std::shared_ptr<ConvexHullShape>> cookConvexHull(
    const std::vector<cyskalyr::Vec3>& points,
    const ConvexCookParams& params = {});

struct ConvexDecompositionParams {
    uint32_t maxHulls = 16;
    uint32_t maxVerticesPerHull = 64;
    /// Maximum allowed concavity ratio (normalized by cluster bounding diagonal) before splitting a cluster.
    float maxConcavity = 0.03f;
    /// If true, only splits clusters whose measured concavity exceeds maxConcavity (concavity-driven V-HACD).
    bool splitByConcavity = true;
    /// Planar clusters (whose hull would be coplanar) are extruded along their area-weighted normal by
    /// +/- this fraction of the cluster bounding diagonal instead of being dropped (0 = drop them).
    float planarClusterHalfThickness = 0.005f;
};

/// Deterministic spatial convex decomposition into a CompoundShape of ConvexHullShapes.
/// Rejects out-of-range triangle indices / non-finite vertices (InvalidArgument). Planar clusters are
/// thickened (see planarClusterHalfThickness) rather than silently dropped; only zero-area clusters are skipped.
[[nodiscard]] Result<std::shared_ptr<CompoundShape>> decomposeConvex(
    const std::vector<cyskalyr::Vec3>& vertices,
    const std::vector<uint32_t>& triangleIndices,
    const ConvexDecompositionParams& params = {});

} // namespace cyphys::cook
