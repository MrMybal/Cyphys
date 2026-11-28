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
    float weldEpsilon = 1e-4f;
    float planeEpsilon = 1e-4f;
};

/// Deterministic 3D Quickhull + exact volume/centerOfMass/inertia calculation (Mirtich signed tetrahedra).
[[nodiscard]] Result<std::shared_ptr<ConvexHullShape>> cookConvexHull(
    const std::vector<Vec3>& points,
    const ConvexCookParams& params = {});

struct ConvexDecompositionParams {
    uint32_t maxHulls = 16;
    uint32_t maxVerticesPerHull = 64;
};

/// Deterministic spatial convex decomposition into a CompoundShape of ConvexHullShapes.
[[nodiscard]] Result<std::shared_ptr<CompoundShape>> decomposeConvex(
    const std::vector<Vec3>& vertices,
    const std::vector<uint32_t>& triangleIndices,
    const ConvexDecompositionParams& params = {});

} // namespace cyphys::cook
