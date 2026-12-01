#include "cyphys/collision/TriangleMeshShape.h"

#include "simd/SimdKernels.h"

#include <cyskalyr/batch/Kernels.h>
#include <cyskalyr/geom/Ray.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>
#include <utility>
#include "math/DeterminismMath.h"
#include "math/PointBounds.h"

namespace cyphys {

namespace {

// sin(0.02 rad): the mesh cooker's default activeEdgeAngleThresholdRad.
constexpr float kActiveEdgeSinThreshold = 0.019998667f;
constexpr uint32_t kNoNeighbor = 0xFFFFFFFFu;

/// The ray prepared once for the node tests (1 / direction, +infinity where it is zero).
inline cyskalyr::RaySlabs slabsOf(const cyskalyr::Vec3& origin, const cyskalyr::Vec3& dir) noexcept {
    cyskalyr::Ray ray;
    ray.origin = origin;
    ray.direction = dir; // any length: distances are measured along `dir`, as by the triangle tests
    return cyskalyr::raySlabs(ray);
}

/// The children of a node hit by the ray before `tMax`: bit i of the mask, entry distance in childT[i].
template <class Node>
inline uint32_t intersectChildren(const cyskalyr::RaySlabs& slabs, float tMax, const Node& node, float* childT) noexcept {
    uint64_t mask = 0;
    cyskalyr::intersectAabbs(slabs, tMax, {node.minX, node.minY, node.minZ, node.maxX, node.maxY, node.maxZ}, childT,
                             &mask, node.childCount);
    return static_cast<uint32_t>(mask);
}

inline void computeSafeInvDir(const cyskalyr::Vec3& dir, float outInvDir[3]) noexcept {
    constexpr float kLarge = 1e30f;
    outInvDir[0] = (cyskalyr::abs(dir.x) > 1e-30f) ? (1.0f / dir.x) : (dir.x < 0.0f ? -kLarge : kLarge);
    outInvDir[1] = (cyskalyr::abs(dir.y) > 1e-30f) ? (1.0f / dir.y) : (dir.y < 0.0f ? -kLarge : kLarge);
    outInvDir[2] = (cyskalyr::abs(dir.z) > 1e-30f) ? (1.0f / dir.z) : (dir.z < 0.0f ? -kLarge : kLarge);
}

using OverlapAabb8Fn = uint32_t (*)(const float[3], const float[3], const float[8], const float[8], const float[8],
                                    const float[8], const float[8], const float[8]) noexcept;

OverlapAabb8Fn overlapKernelFor(CpuBackend resolved) noexcept {
    switch (resolved) {
#if defined(CYPHYS_HAS_AVX2) && CYPHYS_HAS_AVX2
    case CpuBackend::avx512: // comparisons only: the AVX2 kernel is bit-identical on AVX-512 hosts
    case CpuBackend::avx2:
        return &simd::detail::overlapAabb8Avx2;
#endif
#if defined(CYPHYS_HAS_SSE2) && CYPHYS_HAS_SSE2
    case CpuBackend::sse2:
        return &simd::detail::overlapAabb8Sse2;
#endif
#if defined(CYPHYS_HAS_NEON) && CYPHYS_HAS_NEON
    case CpuBackend::neon:
        return &simd::detail::overlapAabb8Neon;
#endif
    case CpuBackend::scalar:
    default:
        return &simd::detail::overlapAabb8Scalar;
    }
}

// Resolved once per backend slot (CPU detection is not re-run per query / node).
OverlapAabb8Fn overlapKernel(CpuBackend requested) noexcept {
    constexpr size_t kSlots = static_cast<size_t>(CpuBackend::sve) + 1;
    static const std::array<OverlapAabb8Fn, kSlots> table = []() noexcept {
        std::array<OverlapAabb8Fn, kSlots> t{};
        for (size_t i = 0; i < kSlots; ++i) {
            t[i] = overlapKernelFor(resolveBackend(static_cast<CpuBackend>(i)));
        }
        return t;
    }();
    const size_t slot = static_cast<size_t>(requested);
    return table[slot < kSlots ? slot : static_cast<size_t>(CpuBackend::scalar)];
}

// Validates a wide BVH (child counts, leaf ranges, pre-order layout => no cycles) and returns its depth.
// Returns false when the tree is malformed or deep enough to overflow a kTraversalStackSize DFS stack.
template <uint32_t Arity, typename Node>
bool validateWideBvh(const std::vector<Node>& nodes, size_t triCount, uint32_t& outDepth) {
    outDepth = 0;
    if (nodes.empty()) {
        return false;
    }
    std::vector<uint32_t> depth(nodes.size(), 0u);
    depth[0] = 1u;
    uint32_t maxDepth = 1u;
    for (size_t idx = 0; idx < nodes.size(); ++idx) {
        const Node& node = nodes[idx];
        if (node.childCount > Arity) {
            return false;
        }
        const uint32_t d = (depth[idx] == 0u) ? 1u : depth[idx];
        for (uint32_t c = 0; c < node.childCount; ++c) {
            const uint32_t ref = node.childRef[c];
            if (Bvh8Node::isLeaf(ref)) {
                const uint64_t first = Bvh8Node::leafFirst(ref);
                const uint64_t count = Bvh8Node::leafCount(ref);
                if (first + count > triCount) {
                    return false;
                }
            } else {
                if (ref <= idx || ref >= nodes.size()) {
                    return false; // not pre-order: could cycle
                }
                depth[ref] = (std::max)(depth[ref], d + 1u);
                maxDepth = (std::max)(maxDepth, d + 1u);
            }
        }
    }
    // A DFS pops one node and pushes at most Arity children.
    const uint64_t worstStack = static_cast<uint64_t>(maxDepth) * (Arity - 1u) + 1u;
    if (worstStack > static_cast<uint64_t>(TriangleMeshShape::kTraversalStackSize)) {
        return false;
    }
    outDepth = maxDepth;
    return true;
}

} // namespace

TriangleMeshShape::TriangleMeshShape(
    std::vector<cyskalyr::Vec3> vertices,
    std::vector<MeshTriangle> triangles,
    std::vector<Vec2> uvs,
    std::vector<Bvh8Node> bvh8Nodes,
    std::vector<Bvh4Node> bvh4Nodes,
    cyskalyr::Aabb bounds)
    : vertices_(std::move(vertices)),
      triangles_(std::move(triangles)),
      uvs_(std::move(uvs)),
      bvh8Nodes_(std::move(bvh8Nodes)),
      bvh4Nodes_(std::move(bvh4Nodes)),
      bounds_(bounds) {
    flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
    // Triangles referencing missing vertices become degenerate (never hit) instead of reading out of bounds.
    const uint32_t vc = static_cast<uint32_t>(vertices_.size());
    for (auto& t : triangles_) {
        if (t.i0 >= vc || t.i1 >= vc || t.i2 >= vc) {
            t.i0 = t.i1 = t.i2 = 0;
        }
    }
    if (vertices_.empty()) {
        triangles_.clear();
    }
    validateBvhs();
    buildEdgeAdjacency();
}

void TriangleMeshShape::validateBvhs() {
    uint32_t depth8 = 0;
    uint32_t depth4 = 0;
    bvh8Usable_ = validateWideBvh<8u>(bvh8Nodes_, triangles_.size(), depth8);
    bvh4Usable_ = validateWideBvh<4u>(bvh4Nodes_, triangles_.size(), depth4);
    bvh8Depth_ = bvh8Usable_ ? depth8 : 0u;
}

void TriangleMeshShape::buildEdgeAdjacency() {
    struct EdgeKey {
        uint32_t lo;
        uint32_t hi;
        uint32_t slot;
    };
    const size_t triCount = triangles_.size();
    edgeNeighbors_.assign(triCount * 3, kNoNeighbor);
    std::vector<EdgeKey> edges;
    edges.reserve(triCount * 3);
    for (uint32_t t = 0; t < static_cast<uint32_t>(triCount); ++t) {
        const MeshTriangle& tri = triangles_[t];
        const uint32_t v[3] = {tri.i0, tri.i1, tri.i2};
        for (uint32_t e = 0; e < 3; ++e) {
            const uint32_t a = v[e];
            const uint32_t b = v[(e + 1) % 3];
            if (a == b) continue;
            edges.push_back(EdgeKey{(std::min)(a, b), (std::max)(a, b), t * 3 + e});
        }
    }
    std::sort(edges.begin(), edges.end(), [](const EdgeKey& x, const EdgeKey& y) {
        if (x.lo != y.lo) return x.lo < y.lo;
        if (x.hi != y.hi) return x.hi < y.hi;
        return x.slot < y.slot;
    });
    for (size_t i = 0; i < edges.size();) {
        size_t j = i + 1;
        while (j < edges.size() && edges[j].lo == edges[i].lo && edges[j].hi == edges[i].hi) ++j;
        if (j - i == 2) { // manifold interior edge
            edgeNeighbors_[edges[i].slot] = edges[i + 1].slot;
            edgeNeighbors_[edges[i + 1].slot] = edges[i].slot;
        }
        i = j;
    }
}

void TriangleMeshShape::recomputeActiveEdges() noexcept {
    for (uint32_t t = 0; t < static_cast<uint32_t>(triangles_.size()); ++t) {
        MeshTriangle& tri = triangles_[t];
        const uint32_t v[3] = {tri.i0, tri.i1, tri.i2};
        const cyskalyr::Vec3 n = cyskalyr::normalizeOr(cyskalyr::cross(vertices_[v[1]] - vertices_[v[0]], vertices_[v[2]] - vertices_[v[0]]), cyskalyr::Vec3::zero(), 1e-6f);
        uint8_t mask = tri.activeEdges;
        for (uint32_t e = 0; e < 3; ++e) {
            const uint32_t nb = edgeNeighbors_[t * 3 + e];
            if (nb == kNoNeighbor) continue; // boundary / non-manifold: keep the cooked flag
            const MeshTriangle& other = triangles_[nb / 3];
            const uint32_t ov[3] = {other.i0, other.i1, other.i2};
            const uint32_t oppVertex = ov[(nb % 3 + 2) % 3];
            const cyskalyr::Vec3 toOpp = cyskalyr::normalizeOr(vertices_[oppVertex] - vertices_[v[e]], cyskalyr::Vec3::zero(), 1e-6f);
            const bool convexRidge = cyskalyr::dot(n, toOpp) < -kActiveEdgeSinThreshold;
            if (convexRidge) {
                mask = static_cast<uint8_t>(mask | (1u << e));
            } else {
                mask = static_cast<uint8_t>(mask & ~(1u << e));
            }
        }
        tri.activeEdges = mask;
    }
}

MassProperties TriangleMeshShape::computeMassProperties(float density) const noexcept {
    const cyskalyr::Vec3 e = bounds_.extents();
    const float vol = (cyskalyr::max)(8.0f * e.x * e.y * e.z, 1.0f); // cm^3
    const float mass = (cyskalyr::max)(vol * density, math::kEpsilon);
    return MassProperties{mass, vol, bounds_.center(), InertiaTensor::box(mass, e)};
}

bool TriangleMeshShape::intersectTriangleRay(
    uint32_t triIndex,
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    const LocalAlphaTestFn& alphaTest) const {
    const MeshTriangle& tri = triangles_[triIndex];
    const cyskalyr::Vec3& v0 = vertices_[tri.i0];
    const cyskalyr::Vec3& v1 = vertices_[tri.i1];
    const cyskalyr::Vec3& v2 = vertices_[tri.i2];

    const cyskalyr::Vec3 e1 = v1 - v0;
    const cyskalyr::Vec3 e2 = v2 - v0;
    const cyskalyr::Vec3 pvec = cyskalyr::cross(dir, e2);
    const float det = cyskalyr::dot(e1, pvec);
    if (cyskalyr::abs(det) <= 1e-6f) { // cm^2 (dir is unit)
        return false;
    }
    const float invDet = 1.0f / det;
    const cyskalyr::Vec3 tvec = origin - v0;
    const float u = cyskalyr::dot(tvec, pvec) * invDet;
    if (u < -1e-6f || u > 1.0f + 1e-6f) {
        return false;
    }
    const cyskalyr::Vec3 qvec = cyskalyr::cross(tvec, e1);
    const float v = cyskalyr::dot(dir, qvec) * invDet;
    if (v < -1e-6f || u + v > 1.0f + 1e-6f) {
        return false;
    }
    const float t = cyskalyr::dot(e2, qvec) * invDet;
    if (t < 0.0f || t > maxT) {
        return false;
    }

    float uvU = u;
    float uvV = v;
    if (uvs_.size() == vertices_.size()) {
        const float w = 1.0f - u - v;
        const Vec2& uv0 = uvs_[tri.i0];
        const Vec2& uv1 = uvs_[tri.i1];
        const Vec2& uv2 = uvs_[tri.i2];
        uvU = w * uv0.u + u * uv1.u + v * uv2.u;
        uvV = w * uv0.v + u * uv1.v + v * uv2.v;
    }

    const bool shouldAlphaTest = alphaTest
        && (tri.surfaceFlags == 0u || (tri.surfaceFlags & TriangleSurfaceFlag_AlphaTested) != 0u);
    if (shouldAlphaTest && !alphaTest(triIndex, tri.materialSlotId, uvU, uvV)) {
        return false;
    }

    cyskalyr::Vec3 n = cyskalyr::normalizeOr(cyskalyr::cross(e1, e2), cyskalyr::Vec3::unitZ(), 1e-6f);
    if (cyskalyr::dot(n, dir) > 0.0f) {
        n = -n;
    }
    outHit.t = t;
    outHit.normal = n;
    outHit.subIndex = triIndex;
    outHit.materialSlotId = tri.materialSlotId;
    outHit.uvU = uvU;
    outHit.uvV = uvV;
    return true;
}

bool TriangleMeshShape::raycastBruteForceLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    const LocalAlphaTestFn& alphaTest) const {
    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};

    for (uint32_t i = 0; i < static_cast<uint32_t>(triangles_.size()); ++i) {
        LocalRayHit cand{};
        if (intersectTriangleRay(i, origin, dir, bestT, cand, alphaTest)) {
            if (!hit || cand.t < bestT || (cand.t == bestT && i < best.subIndex)) {
                bestT = cand.t;
                best = cand;
                hit = true;
            }
        }
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

namespace {

// Shared near-to-far wide-BVH ray traversal. Children hit by the ray are pushed far-to-near (nearest popped
// first) and every pop / push is culled against the current best t. Returns false on (theoretically
// impossible after validation) stack overflow so the caller can fall back to the exact brute-force path.
template <uint32_t Arity, typename Node, typename IntersectFn, typename LeafFn>
bool traverseRayWide(
    const std::vector<Node>& nodes,
    const float rayO[3],
    const float rayInvD[3],
    float& bestT,
    IntersectFn&& intersect,
    LeafFn&& leaf) {
    struct StackItem {
        uint32_t nodeIdx;
        float tMin;
    };
    StackItem stack[TriangleMeshShape::kTraversalStackSize];
    int sp = 0;
    stack[sp++] = StackItem{0u, 0.0f};

    while (sp > 0) {
        const StackItem cur = stack[--sp];
        if (cur.tMin > bestT) {
            continue;
        }
        const Node& node = nodes[cur.nodeIdx];

        alignas(32) float childT[Arity] = {};
        uint32_t mask = intersect(rayO, rayInvD, bestT, node, childT);
        const uint32_t validMask = (node.childCount >= Arity) ? ((1u << Arity) - 1u) : ((1u << node.childCount) - 1u);
        mask &= validMask;

        struct HitChild {
            uint32_t ref;
            float t;
        };
        HitChild hits[Arity];
        int hitCount = 0;
        for (uint32_t c = 0; c < node.childCount; ++c) {
            if ((mask & (1u << c)) != 0) {
                hits[hitCount++] = HitChild{node.childRef[c], childT[c]};
            }
        }
        // Insertion sort descending by t (closest at the end => popped first).
        for (int i = 1; i < hitCount; ++i) {
            const HitChild key = hits[i];
            int j = i - 1;
            while (j >= 0 && hits[j].t < key.t) {
                hits[j + 1] = hits[j];
                --j;
            }
            hits[j + 1] = key;
        }

        for (int i = 0; i < hitCount; ++i) {
            if (hits[i].t > bestT) {
                continue;
            }
            const uint32_t ref = hits[i].ref;
            if (Bvh8Node::isLeaf(ref)) {
                leaf(Bvh8Node::leafFirst(ref), Bvh8Node::leafCount(ref));
            } else {
                if (sp >= TriangleMeshShape::kTraversalStackSize) {
                    return false;
                }
                stack[sp++] = StackItem{ref, hits[i].t};
            }
        }
    }
    return true;
}

} // namespace

bool TriangleMeshShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend simdBackend,
    const LocalAlphaTestFn& alphaTest) const {
    if (triangles_.empty()) {
        return false;
    }
    if (!bvh8Usable_) {
        return raycastBruteForceLocal(origin, dir, maxT, outHit, alphaTest);
    }

    const float rayO[3] = {origin.x, origin.y, origin.z};
    float rayInvD[3];
    computeSafeInvDir(dir, rayInvD);

    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};
    const bool complete = traverseRayWide<8u>(
        bvh8Nodes_, rayO, rayInvD, bestT,
        [&](const float o[3], const float inv[3], float tMax, const Bvh8Node& node, float* childT) {
            // Cyphys' 8-wide kernel: 4.95 ns per node against 5.40 for cyskalyr::intersectAabbs (same masks).
            return simd::intersectRayAabb8(o, inv, tMax, node.minX, node.minY, node.minZ,
                                           node.maxX, node.maxY, node.maxZ, childT, simdBackend);
        },
        [&](uint32_t first, uint32_t count) {
            for (uint32_t k = 0; k < count; ++k) {
                const uint32_t triIdx = first + k;
                LocalRayHit cand{};
                if (intersectTriangleRay(triIdx, origin, dir, bestT, cand, alphaTest)) {
                    if (!hit || cand.t < bestT || (cand.t == bestT && triIdx < best.subIndex)) {
                        bestT = cand.t;
                        best = cand;
                        hit = true;
                    }
                }
            }
        });
    if (!complete) {
        return raycastBruteForceLocal(origin, dir, maxT, outHit, alphaTest);
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

bool TriangleMeshShape::raycastBvh4Local(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend simdBackend,
    const LocalAlphaTestFn& alphaTest) const {
    if (triangles_.empty()) {
        return false;
    }
    if (!bvh4Usable_) {
        return raycastBruteForceLocal(origin, dir, maxT, outHit, alphaTest);
    }

    const float rayO[3] = {origin.x, origin.y, origin.z};
    float rayInvD[3];
    computeSafeInvDir(dir, rayInvD);
    const cyskalyr::RaySlabs slabs = slabsOf(origin, dir);
    static_cast<void>(simdBackend); // CySkalyr picks its own instruction set, with the same results on each

    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};
    const bool complete = traverseRayWide<4u>(
        bvh4Nodes_, rayO, rayInvD, bestT,
        [&](const float*, const float*, float tMax, const Bvh4Node& node, float* childT) {
            // cyskalyr::intersectAabbs: 4.31 ns per 4-child node against 4.88 for Cyphys' kernel (same masks).
            return intersectChildren(slabs, tMax, node, childT);
        },
        [&](uint32_t first, uint32_t count) {
            for (uint32_t k = 0; k < count; ++k) {
                const uint32_t triIdx = first + k;
                LocalRayHit cand{};
                if (intersectTriangleRay(triIdx, origin, dir, bestT, cand, alphaTest)) {
                    if (!hit || cand.t < bestT || (cand.t == bestT && triIdx < best.subIndex)) {
                        bestT = cand.t;
                        best = cand;
                        hit = true;
                    }
                }
            }
        });
    if (!complete) {
        return raycastBruteForceLocal(origin, dir, maxT, outHit, alphaTest);
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

template <typename Fn>
void TriangleMeshShape::bruteForceAabb(const cyskalyr::Aabb& queryBox, Fn&& fn) const {
    for (uint32_t i = 0; i < static_cast<uint32_t>(triangles_.size()); ++i) {
        const MeshTriangle& tri = triangles_[i];
        cyskalyr::Aabb tb = cyskalyr::Aabb::empty();
        tb.expand(vertices_[tri.i0]);
        tb.expand(vertices_[tri.i1]);
        tb.expand(vertices_[tri.i2]);
        if (cyskalyr::overlaps(tb, queryBox)) {
            fn(i);
        }
    }
}

void TriangleMeshShape::queryAabbLocal(
    const cyskalyr::Aabb& queryBox,
    FunctionRef<void(uint32_t triIndex)> callback,
    CpuBackend simdBackend) const {
    if (triangles_.empty() || !cyskalyr::overlaps(bounds_, queryBox)) {
        return;
    }
    if (!bvh8Usable_) {
        bruteForceAabb(queryBox, callback);
        return;
    }

    // Cyphys' 8-wide kernel: 3.14 ms for 20000 queries on a 32768-triangle terrain against 3.48 with
    // cyskalyr::overlapAabbs (the same triangles found).
    const OverlapAabb8Fn overlap = overlapKernel(simdBackend);
    const float qMin[3] = {queryBox.lower.x, queryBox.lower.y, queryBox.lower.z};
    const float qMax[3] = {queryBox.upper.x, queryBox.upper.y, queryBox.upper.z};

    uint32_t stack[kTraversalStackSize];
    int sp = 0;
    stack[sp++] = 0u;

    while (sp > 0) {
        const Bvh8Node& node = bvh8Nodes_[stack[--sp]];
        uint32_t mask = overlap(qMin, qMax, node.minX, node.minY, node.minZ, node.maxX, node.maxY, node.maxZ);
        mask &= (node.childCount >= 8u) ? 0xFFu : ((1u << node.childCount) - 1u);
        while (mask != 0u) {
            const uint32_t c = static_cast<uint32_t>(std::countr_zero(mask));
            mask &= mask - 1u;
            const uint32_t ref = node.childRef[c];
            if (Bvh8Node::isLeaf(ref)) {
                const uint32_t first = Bvh8Node::leafFirst(ref);
                const uint32_t count = Bvh8Node::leafCount(ref);
                for (uint32_t k = 0; k < count; ++k) {
                    callback(first + k);
                }
            } else {
                // Validation bounds the stack (depth * 7 + 1 <= kTraversalStackSize), so this cannot fail;
                // it is checked anyway and never drops a subtree: the query restarts on the exact brute-force path.
                if (sp < kTraversalStackSize) {
                    stack[sp++] = ref;
                } else {
                    bruteForceAabb(queryBox, callback);
                    return;
                }
            }
        }
    }
}

bool TriangleMeshShape::refitVertices(const cyskalyr::Vec3* base, size_t vertexCount, size_t strideBytes) noexcept {
    if (!base || vertexCount != vertices_.size() || strideBytes < sizeof(cyskalyr::Vec3)) {
        return false;
    }

    const auto* bytes = reinterpret_cast<const unsigned char*>(base);
    for (size_t i = 0; i < vertexCount; ++i) {
        std::memcpy(&vertices_[i], bytes + i * strideBytes, sizeof(cyskalyr::Vec3));
    }
    const cyskalyr::Aabb newRootBounds = detail::boundsOfPoints(vertices_.data(), vertexCount);
    bounds_ = !newRootBounds.isEmpty() ? newRootBounds : cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {1.0f, 1.0f, 1.0f});

    auto leafBounds = [&](uint32_t first, uint32_t count) noexcept -> cyskalyr::Aabb {
        cyskalyr::Aabb b = cyskalyr::Aabb::empty();
        for (uint32_t k = 0; k < count; ++k) {
            const auto& tri = triangles_[first + k];
            b.expand(vertices_[tri.i0]);
            b.expand(vertices_[tri.i1]);
            b.expand(vertices_[tri.i2]);
        }
        return b;
    };

    // Nodes are stored in pre-order (validated: parent index < child index), so a reverse pass refits
    // bottom-up with zero allocation. Unvalidated trees are not touched (queries never use them).
    if (bvh8Usable_) {
        for (size_t idx = bvh8Nodes_.size(); idx-- > 0;) {
            auto& node = bvh8Nodes_[idx];
            for (uint32_t c = 0; c < node.childCount; ++c) {
                const uint32_t ref = node.childRef[c];
                cyskalyr::Aabb cb = cyskalyr::Aabb::empty();
                if (Bvh8Node::isLeaf(ref)) {
                    cb = leafBounds(Bvh8Node::leafFirst(ref), Bvh8Node::leafCount(ref));
                } else {
                    const auto& child = bvh8Nodes_[ref];
                    for (uint32_t gc = 0; gc < child.childCount; ++gc) {
                        cb.expand(cyskalyr::Vec3{child.minX[gc], child.minY[gc], child.minZ[gc]});
                        cb.expand(cyskalyr::Vec3{child.maxX[gc], child.maxY[gc], child.maxZ[gc]});
                    }
                }
                node.minX[c] = cb.lower.x; node.minY[c] = cb.lower.y; node.minZ[c] = cb.lower.z;
                node.maxX[c] = cb.upper.x; node.maxY[c] = cb.upper.y; node.maxZ[c] = cb.upper.z;
            }
        }
    }

    if (bvh4Usable_) {
        for (size_t idx = bvh4Nodes_.size(); idx-- > 0;) {
            auto& node = bvh4Nodes_[idx];
            for (uint32_t c = 0; c < node.childCount; ++c) {
                const uint32_t ref = node.childRef[c];
                cyskalyr::Aabb cb = cyskalyr::Aabb::empty();
                if (Bvh8Node::isLeaf(ref)) {
                    cb = leafBounds(Bvh8Node::leafFirst(ref), Bvh8Node::leafCount(ref));
                } else {
                    const auto& child = bvh4Nodes_[ref];
                    for (uint32_t gc = 0; gc < child.childCount; ++gc) {
                        cb.expand(cyskalyr::Vec3{child.minX[gc], child.minY[gc], child.minZ[gc]});
                        cb.expand(cyskalyr::Vec3{child.maxX[gc], child.maxY[gc], child.maxZ[gc]});
                    }
                }
                node.minX[c] = cb.lower.x; node.minY[c] = cb.lower.y; node.minZ[c] = cb.lower.z;
                node.maxX[c] = cb.upper.x; node.maxY[c] = cb.upper.y; node.maxZ[c] = cb.upper.z;
            }
        }
    }

    // Deformation changes dihedral angles: refresh the anti-ghost masks so former flat seams that became
    // ridges (or vice versa) are classified correctly.
    recomputeActiveEdges();
    return true;
}

} // namespace cyphys
