#pragma once

#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/core/Status.h"

#include <cstdint>
#include <memory>
#include <vector>

namespace cyphys::cook {

/// Maximum triangle count of a cooked TriangleMeshShape: BVH leaf references store the first
/// triangle index in 24 bits (Bvh8Node::makeLeaf), so larger meshes are rejected (CapacityExceeded).
inline constexpr uint32_t kMaxBvhTriangles = 1u << 24;

/// Depth guarantees (root = depth 1) of cooked wide BVHs. TriangleMeshShape traverses with fixed
/// 128-entry stacks; each level pops one node and pushes at most `arity` children, so the stack
/// need is (arity - 1) * depth + 1 <= 128  =>  BVH8 depth <= 18, BVH4 depth <= 42.
/// cookTriangleMesh guarantees these bounds (SAH is replaced by median splits beyond BVH2 depth 30,
/// and a breadth-first collapse is used whenever the SAH-greedy collapse would be too deep);
/// deserializeShape rejects any stored BVH that violates them.
inline constexpr uint32_t kMaxBvh8Depth = 18;
inline constexpr uint32_t kMaxBvh4Depth = 42;

struct BvhCookParams {
    uint32_t maxLeafTriangles = 4;
    /// Dihedral angle threshold (radians) below which an internal edge is considered coplanar/concave (inactive).
    float activeEdgeAngleThresholdRad = 0.02f;
    uint32_t shapeFlags = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
};

struct MeshInput {
    std::vector<cyskalyr::Vec3> vertices;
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
