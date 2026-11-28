#pragma once

#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/core/Status.h"

#include <cstdint>
#include <memory>
#include <vector>

namespace cyphys::cook {

struct BvhCookParams {
    uint32_t maxLeafTriangles = 4;
    /// Dihedral angle threshold (radians) below which an internal edge is considered coplanar/concave (inactive).
    float activeEdgeAngleThresholdRad = 0.02f;
    uint32_t shapeFlags = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
};

struct MeshInput {
    std::vector<Vec3> vertices;
    std::vector<uint32_t> indices; // 3 indices per triangle
    std::vector<Vec2> uvs;         // optional: either empty or same size as vertices
    std::vector<uint16_t> triangleMaterialSlots; // optional: either empty or indices.size()/3
    std::vector<uint8_t> triangleSurfaceFlags;   // optional: TriangleSurfaceFlags per triangle
};

/// Builds a SAH BVH2, collapses into SIMD BVH4 & BVH8, and computes anti-ghost active edge masks.
[[nodiscard]] Result<std::shared_ptr<TriangleMeshShape>> cookTriangleMesh(
    const MeshInput& input,
    const BvhCookParams& params = {});

} // namespace cyphys::cook
