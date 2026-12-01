#pragma once

#include "cyphys/collision/FunctionRef.h"
#include "cyphys/collision/Shape.h"

#include <array>
#include <cstdint>
#include <vector>

namespace cyphys {

struct Vec2 {
    float u = 0.0f;
    float v = 0.0f;
};

enum TriangleSurfaceFlags : uint8_t {
    TriangleSurfaceFlag_None = 0u,
    TriangleSurfaceFlag_Opaque = 1u << 0,
    TriangleSurfaceFlag_AlphaTested = 1u << 1,
    TriangleSurfaceFlag_DoubleSided = 1u << 2,
    TriangleSurfaceFlag_BlocksCollision = 1u << 3,
    TriangleSurfaceFlag_BlocksVisibility = 1u << 4,
};

struct MeshTriangle {
    uint32_t i0 = 0;
    uint32_t i1 = 0;
    uint32_t i2 = 0;
    uint8_t activeEdges = 0x7u; // bit 0: edge(i0,i1), bit 1: edge(i1,i2), bit 2: edge(i2,i0)
    uint8_t surfaceFlags = 0u;  // TriangleSurfaceFlags bitmask (0 = unspecified / default)
    uint16_t materialSlotId = 0;
};

/// Cache-aligned 8-wide SIMD BVH node (SoA bounds for AVX2/AVX-512 and 2x SSE2/NEON).
struct alignas(64) Bvh8Node {
    float minX[8] = {};
    float minY[8] = {};
    float minZ[8] = {};
    float maxX[8] = {};
    float maxY[8] = {};
    float maxZ[8] = {};
    /// High bit (0x80000000u) set => leaf: lower 24 bits = first triangle index, bits 24..30 = tri count (1..127).
    /// High bit clear => internal node index in TriangleMeshShape::bvh8Nodes().
    uint32_t childRef[8] = {};
    uint32_t childCount = 0;

    static constexpr uint32_t kLeafFlag = 0x80000000u;

    [[nodiscard]] static constexpr bool isLeaf(uint32_t ref) noexcept {
        return (ref & kLeafFlag) != 0;
    }

    [[nodiscard]] static constexpr uint32_t makeLeaf(uint32_t firstTri, uint32_t triCount) noexcept {
        return kLeafFlag | ((triCount & 0x7Fu) << 24) | (firstTri & 0x00FFFFFFu);
    }

    [[nodiscard]] static constexpr uint32_t leafFirst(uint32_t ref) noexcept {
        return ref & 0x00FFFFFFu;
    }

    [[nodiscard]] static constexpr uint32_t leafCount(uint32_t ref) noexcept {
        return (ref >> 24) & 0x7Fu;
    }
};

/// 4-wide SIMD BVH node (SoA bounds for SSE2/NEON or BVH4 traversal).
struct alignas(64) Bvh4Node {
    float minX[4] = {};
    float minY[4] = {};
    float minZ[4] = {};
    float maxX[4] = {};
    float maxY[4] = {};
    float maxZ[4] = {};
    uint32_t childRef[4] = {};
    uint32_t childCount = 0;
};

class TriangleMeshShape final : public Shape {
public:
    TriangleMeshShape() noexcept {
        flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
    }

    TriangleMeshShape(
        std::vector<cyskalyr::Vec3> vertices,
        std::vector<MeshTriangle> triangles,
        std::vector<Vec2> uvs,
        std::vector<Bvh8Node> bvh8Nodes,
        std::vector<Bvh4Node> bvh4Nodes,
        cyskalyr::Aabb bounds);

    /// Maximum traversal stack depth supported by the fixed-size BVH stacks. The constructor validates both
    /// trees (child ranges, pre-order layout, depth); a tree that could overflow the stack is never traversed
    /// with it: queries fall back to the exact brute-force path instead of silently dropping subtrees.
    static constexpr int kTraversalStackSize = 256;

    /// True when the BVH8 / BVH4 passed validation and is used by queries.
    [[nodiscard]] bool bvh8Usable() const noexcept { return bvh8Usable_; }
    [[nodiscard]] bool bvh4Usable() const noexcept { return bvh4Usable_; }
    /// Depth (in internal nodes, root = 1) of the validated BVH8, 0 if unusable.
    [[nodiscard]] uint32_t bvh8Depth() const noexcept { return bvh8Depth_; }

    [[nodiscard]] const std::vector<cyskalyr::Vec3>& vertices() const noexcept { return vertices_; }
    [[nodiscard]] const std::vector<MeshTriangle>& triangles() const noexcept { return triangles_; }
    [[nodiscard]] const std::vector<Vec2>& uvs() const noexcept { return uvs_; }
    [[nodiscard]] const std::vector<Bvh8Node>& bvh8Nodes() const noexcept { return bvh8Nodes_; }
    [[nodiscard]] const std::vector<Bvh4Node>& bvh4Nodes() const noexcept { return bvh4Nodes_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::TriangleMesh; }
    [[nodiscard]] bool isConvex() const noexcept override { return false; }
    [[nodiscard]] cyskalyr::Aabb localBounds() const noexcept override { return bounds_; }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

    /// Explicit BVH4 traversal (node tests by cyskalyr::intersectAabbs).
    [[nodiscard]] bool raycastBvh4Local(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const;

    /// Exact brute-force reference raycast (for regression testing).
    [[nodiscard]] bool raycastBruteForceLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        const LocalAlphaTestFn& alphaTest = {}) const;

    /// Enumerates triangles whose leaf AABBs overlap queryBox, in deterministic BVH traversal order (a pure
    /// function of the tree and the box; identical on every SIMD backend). Never allocates.
    void queryAabbLocal(
        const cyskalyr::Aabb& queryBox,
        FunctionRef<void(uint32_t triIndex)> callback,
        CpuBackend simdBackend = CpuBackend::automatic) const;

    [[nodiscard]] bool intersectTriangleRay(
        uint32_t triIndex,
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        const LocalAlphaTestFn& alphaTest) const;

    /// Real-time zero-allocation in-place BVH4 & BVH8 refit for deformable meshes (Skinning / Morph Targets).
    /// Expects `vertexCount == vertices().size()`. Returns true on success.
    /// The anti-ghost active-edge masks are recomputed from the deformed geometry (dihedral test with the
    /// cooker's default threshold) using the edge adjacency precomputed at construction; boundary and
    /// non-manifold edges keep their current flag.
    bool refitVertices(const cyskalyr::Vec3* newVertices, size_t vertexCount) noexcept {
        return refitVertices(newVertices, vertexCount, sizeof(cyskalyr::Vec3));
    }
    /// Strided source: vertex i is read (unaligned-safe) at reinterpret_cast<const std::byte*>(base) + i * strideBytes
    /// (strideBytes >= sizeof(cyskalyr::Vec3)), e.g. the position member of an interleaved particle array.
    bool refitVertices(const cyskalyr::Vec3* base, size_t vertexCount, size_t strideBytes) noexcept;
    bool refitVertices(const std::vector<cyskalyr::Vec3>& newVertices) noexcept {
        return refitVertices(newVertices.data(), newVertices.size());
    }

    /// Recomputes every interior edge's active flag from the current vertices (zero allocation).
    void recomputeActiveEdges() noexcept;

private:
    void validateBvhs();
    void buildEdgeAdjacency();
    template <typename Fn>
    void bruteForceAabb(const cyskalyr::Aabb& queryBox, Fn&& fn) const;

    std::vector<cyskalyr::Vec3> vertices_;
    std::vector<MeshTriangle> triangles_;
    std::vector<Vec2> uvs_;
    std::vector<Bvh8Node> bvh8Nodes_;
    std::vector<Bvh4Node> bvh4Nodes_;
    /// Per triangle edge (3 * tri + localEdge): neighbour (3 * tri + localEdge) or 0xFFFFFFFF (boundary).
    std::vector<uint32_t> edgeNeighbors_;
    cyskalyr::Aabb bounds_ = cyskalyr::Aabb::empty();
    bool bvh8Usable_ = false;
    bool bvh4Usable_ = false;
    uint32_t bvh8Depth_ = 0;
};

} // namespace cyphys
