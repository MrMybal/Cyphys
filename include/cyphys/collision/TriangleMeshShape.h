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

/// 8-wide BVH node with float bounds: what the mesh cooker builds and what .cyphys version 2 stores. A
/// TriangleMeshShape turns it into QuantizedBvh8Node and does not keep it.
struct alignas(64) Bvh8Node {
    float minX[8] = {};
    float minY[8] = {};
    float minZ[8] = {};
    float maxX[8] = {};
    float maxY[8] = {};
    float maxZ[8] = {};
    /// High bit (0x80000000u) set => leaf: lower 24 bits = first triangle index, bits 24..30 = tri count (1..127).
    /// High bit clear => internal node index in the node array.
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

/// The grid the BVH8 of a TriangleMeshShape stores its boxes on: per axis, at most 65534 steps of 2^exponent
/// from `origin`. One grid for the whole mesh, so a box query is converted to grid steps once and every node
/// test is integer comparisons.
struct Bvh8Grid {
    /// Smallest and largest step exponent (steps from about 1e-12 cm to 1e12 cm).
    static constexpr int kMinExponent = -40;
    static constexpr int kMaxExponent = 40;
    /// Largest coordinate of a box, in steps.
    static constexpr uint32_t kMaxCoordinate = 65534u;

    float origin[3] = {};
    int8_t exponent[3] = {};

    /// True when the origin is finite and the exponents are in range.
    [[nodiscard]] bool valid() const noexcept;
};

/// 8-wide BVH node of a TriangleMeshShape, 128 bytes (Bvh8Node takes 256). The boxes of the children are stored
/// in steps of the mesh's Bvh8Grid, lower corners rounded down and upper corners rounded up: a stored box always
/// contains the box it was made from, so a traversal visits every child the float boxes would have visited,
/// and sometimes one more.
struct alignas(64) QuantizedBvh8Node {
    /// lower[0] of an unused slot. Used slots come first.
    static constexpr uint16_t kNoChild = 0xFFFFu;

    uint16_t lower[3][8] = {{kNoChild, kNoChild, kNoChild, kNoChild, kNoChild, kNoChild, kNoChild, kNoChild}, {}, {}};
    /// [axis][child]. A child without a box (it overlaps nothing) has lower[1] == kNoChild and upper 0.
    uint16_t upper[3][8] = {};
    uint32_t childRef[8] = {}; ///< Same encoding as Bvh8Node::childRef.

    /// Number of children: the slots before the first unused one.
    [[nodiscard]] uint32_t childCount() const noexcept {
        uint32_t count = 0;
        while (count < 8u && lower[0][count] != kNoChild) {
            ++count;
        }
        return count;
    }
    /// True when no used slot follows an unused one.
    [[nodiscard]] bool slotsWellFormed() const noexcept {
        for (uint32_t i = childCount(); i < 8u; ++i) {
            if (lower[0][i] != kNoChild) {
                return false;
            }
        }
        return true;
    }
};
static_assert(sizeof(QuantizedBvh8Node) == 128, "QuantizedBvh8Node is 128 bytes");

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

    /// The same from nodes that are already quantised (what .cyphys version 3 stores): they are kept as given,
    /// with their grid.
    TriangleMeshShape(
        std::vector<cyskalyr::Vec3> vertices,
        std::vector<MeshTriangle> triangles,
        std::vector<Vec2> uvs,
        std::vector<QuantizedBvh8Node> bvh8Nodes,
        const Bvh8Grid& bvh8Grid,
        std::vector<Bvh4Node> bvh4Nodes,
        cyskalyr::Aabb bounds);

    /// Maximum traversal stack depth supported by the fixed-size BVH stacks. The constructor validates both
    /// trees (child ranges, pre-order layout, depth); a tree that could overflow the stack is never traversed
    /// with it: queries fall back to the exact brute-force path instead of silently dropping subtrees.
    static constexpr int kTraversalStackSize = 256;

    /// True when the BVH8 / BVH4 passed validation and is used by queries. The BVH8 must also hold boxes a
    /// grid can store (no NaN bound, a finite extent of at most about 7e16 cm).
    [[nodiscard]] bool bvh8Usable() const noexcept { return bvh8Usable_; }
    [[nodiscard]] bool bvh4Usable() const noexcept { return bvh4Usable_; }
    /// Depth (in internal nodes, root = 1) of the validated BVH8, 0 if unusable.
    [[nodiscard]] uint32_t bvh8Depth() const noexcept { return bvh8Usable_ ? bvh8Depth_ : 0u; }

    [[nodiscard]] const std::vector<cyskalyr::Vec3>& vertices() const noexcept { return vertices_; }
    [[nodiscard]] const std::vector<MeshTriangle>& triangles() const noexcept { return triangles_; }
    [[nodiscard]] const std::vector<Vec2>& uvs() const noexcept { return uvs_; }
    [[nodiscard]] const std::vector<QuantizedBvh8Node>& bvh8Nodes() const noexcept { return bvh8Nodes_; }
    /// The grid of the boxes of bvh8Nodes().
    [[nodiscard]] const Bvh8Grid& bvh8Grid() const noexcept { return bvh8Grid_; }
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

    /// Enumerates the triangles whose own AABB a box meets when it moves by `displacement`, the nearest parts of the
    /// tree first. `callback` returns the fraction of the displacement beyond which nothing matters any more (the best
    /// hit so far; maxFraction to go on): what starts beyond it is skipped. A long move costs what lies along it, not
    /// what lies in the box around it. Triangles that are not quite met may be reported too. Never allocates.
    void castBoxLocal(
        const cyskalyr::Aabb& box,
        const cyskalyr::Vec3& displacement,
        float maxFraction,
        FunctionRef<float(uint32_t triIndex)> callback) const;

    /// Enumerates the triangles whose own AABB overlaps queryBox (touching boxes overlap), in BVH traversal
    /// order. The set is the one of the brute-force path: the tree only skips triangles, it never decides.
    /// The order is a pure function of the tree; set and order are identical on every SIMD backend.
    /// Never allocates.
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
    /// Expects `vertexCount == vertices().size()`. Returns true on success. The BVH8 gets a new grid from the
    /// new bounds; vertices no grid can hold (NaN, infinite) leave the BVH8 unused until a later refit: queries
    /// then take the brute-force path.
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
    void finishConstruction(bool bvh8GridsValid);
    void buildEdgeAdjacency();
    template <typename Fn>
    void bruteForceAabb(const cyskalyr::Aabb& queryBox, Fn&& fn) const;

    std::vector<cyskalyr::Vec3> vertices_;
    std::vector<MeshTriangle> triangles_;
    std::vector<Vec2> uvs_;
    std::vector<QuantizedBvh8Node> bvh8Nodes_;
    Bvh8Grid bvh8Grid_{};
    std::vector<Bvh4Node> bvh4Nodes_;
    /// Per triangle edge (3 * tri + localEdge): neighbour (3 * tri + localEdge) or 0xFFFFFFFF (boundary).
    std::vector<uint32_t> edgeNeighbors_;
    cyskalyr::Aabb bounds_ = cyskalyr::Aabb::empty();
    bool bvh8Usable_ = false;
    bool bvh8Structured_ = false; // child counts, ranges, pre-order and depth are valid (boxes aside)
    bool bvh4Usable_ = false;
    uint32_t bvh8Depth_ = 0;
};

} // namespace cyphys
