#include "cyphys/collision/TriangleMeshShape.h"

#include <cyskalyr/batch/Kernels.h>
#include <cyskalyr/geom/Ray.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>
#include <utility>
#include "collision/BoxSweep.h"
#include "collision/RayTriangle.h"
#include "math/PointBounds.h"

// The node test of a box query compares 16-bit steps, eight children at a time where SSE2 is the baseline
// (every x86-64); elsewhere a plain loop does the same comparisons.
#if defined(__x86_64__) || defined(_M_X64)
#define CYPHYS_MESH_BVH_SSE2 1
#include <emmintrin.h>
#else
#define CYPHYS_MESH_BVH_SSE2 0
#endif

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

/// Asks for the two cache lines of a node that a traversal has just decided to visit.
template <class Node>
inline void prefetchNode(const Node* node) noexcept {
#if CYPHYS_MESH_BVH_SSE2
    _mm_prefetch(reinterpret_cast<const char*>(node), _MM_HINT_T0);
    _mm_prefetch(reinterpret_cast<const char*>(node) + 64, _MM_HINT_T0);
#else
    static_cast<void>(node);
#endif
}

/// The children of a float node hit by the ray before `tMax`: bit i of the mask, entry distance in childT[i].
template <class Node>
inline uint32_t intersectChildren(const cyskalyr::RaySlabs& slabs, float tMax, const Node& node, float* childT) noexcept {
    uint64_t mask = 0;
    cyskalyr::intersectAabbs(slabs, tMax, {node.minX, node.minY, node.minZ, node.maxX, node.maxY, node.maxZ}, childT,
                             &mask, node.childCount);
    return static_cast<uint32_t>(mask);
}

// ---------------------------------------------------------------------------------------------------------------
// Quantised BVH8
//
// A coordinate x of the mesh is at (x - origin) * 2^-exponent steps on the grid of the tree. A stored lower
// corner is that number rounded down, a stored upper corner rounded up, both computed in double, where the
// subtraction of two floats is exact: the stored box contains the float box.
//
// A query box goes on the grid in float (one subtraction, one exact product by a power of two), lower corner
// rounded down and upper corner rounded up. Grid points are floats, and rounding a float subtraction never
// crosses a float: when x - origin is at least n steps, so is its rounded value. Hence "lo <= queryUpper"
// implies storedLower(lo) <= queryUpperSteps: a node test on the grid never misses a child whose float box
// overlaps the query box.
//
// A ray is moved onto the grid once (origin and direction divided by the step per axis: the distances along
// the ray are unchanged), and tested against the stored boxes converted to float, which is exact.
// ---------------------------------------------------------------------------------------------------------------

/// 2^e as a float, for the exponents of a grid and their opposites.
inline float pow2(int e) noexcept {
    return std::bit_cast<float>(static_cast<uint32_t>(e + 127) << 23);
}

/// The steps of the grid from `origin` to x, exactly (see above).
inline double gridSteps(float x, float origin, int exponent) noexcept {
    return std::ldexp(static_cast<double>(x) - static_cast<double>(origin), -exponent);
}

/// The grid that holds `box`: the finest steps that span it in at most kMaxCoordinate steps per axis. False
/// when a bound is not finite, the box is empty or it needs a step above 2^kMaxExponent.
bool makeGrid(const cyskalyr::Aabb& box, Bvh8Grid& grid) noexcept {
    const float lo[3] = {box.lower.x, box.lower.y, box.lower.z};
    const float hi[3] = {box.upper.x, box.upper.y, box.upper.z};
    for (int a = 0; a < 3; ++a) {
        if (!std::isfinite(lo[a]) || !std::isfinite(hi[a]) || lo[a] > hi[a]) {
            return false;
        }
        const double extent = static_cast<double>(hi[a]) - static_cast<double>(lo[a]);
        int e = Bvh8Grid::kMinExponent;
        if (extent > 0.0) {
            int k = 0;
            static_cast<void>(std::frexp(extent, &k)); // extent = m * 2^k, 0.5 <= m < 1
            e = k - 16;                                // 32768 to 65535 steps
            if (std::ldexp(extent, -e) > static_cast<double>(Bvh8Grid::kMaxCoordinate)) {
                ++e;
            }
            if (e > Bvh8Grid::kMaxExponent) {
                return false;
            }
            e = (std::max)(e, Bvh8Grid::kMinExponent);
        }
        grid.origin[a] = lo[a];
        grid.exponent[a] = static_cast<int8_t>(e);
    }
    return true;
}

/// A child that overlaps nothing: no node test reports it (lower[1] is above every query coordinate).
inline void setBoxless(QuantizedBvh8Node& node, uint32_t c) noexcept {
    node.lower[0][c] = 0u;
    node.lower[1][c] = QuantizedBvh8Node::kNoChild;
    node.lower[2][c] = 0u;
    node.upper[0][c] = node.upper[1][c] = node.upper[2][c] = 0u;
}

inline bool isBoxless(const QuantizedBvh8Node& node, uint32_t c) noexcept {
    return node.lower[1][c] == QuantizedBvh8Node::kNoChild;
}

/// Stores the float box [lo, hi] of child c: lower corner rounded down, upper corner rounded up. The box is
/// inside the grid when the grid was made from a box that contains it (the clamp then changes nothing).
inline void setBox(QuantizedBvh8Node& node, uint32_t c, const Bvh8Grid& grid, const cyskalyr::Aabb& box) noexcept {
    const float lo[3] = {box.lower.x, box.lower.y, box.lower.z};
    const float hi[3] = {box.upper.x, box.upper.y, box.upper.z};
    const double top = static_cast<double>(Bvh8Grid::kMaxCoordinate);
    for (int a = 0; a < 3; ++a) {
        double sLo = std::floor(gridSteps(lo[a], grid.origin[a], grid.exponent[a]));
        double sHi = std::ceil(gridSteps(hi[a], grid.origin[a], grid.exponent[a]));
        sLo = (sLo > 0.0) ? sLo : 0.0; // also turns a NaN into 0
        sLo = (sLo < top) ? sLo : top;
        sHi = (sHi > 0.0) ? sHi : 0.0;
        sHi = (sHi < top) ? sHi : top;
        node.lower[a][c] = static_cast<uint16_t>(sLo);
        node.upper[a][c] = static_cast<uint16_t>(sHi);
    }
}

/// The quantised node of each float node, on one grid made from every box of the tree. A child whose float box
/// is inverted on an axis has no box: it overlaps nothing (cyskalyr::overlapAabbs has the same rule). False
/// when the tree cannot be stored (a NaN bound, more than 8 children, boxes no grid can hold): its nodes must
/// not be traversed then.
bool quantizeBvh8(const std::vector<Bvh8Node>& in, std::vector<QuantizedBvh8Node>& out, Bvh8Grid& grid) {
    out.assign(in.size(), QuantizedBvh8Node{});
    grid = Bvh8Grid{};
    grid.exponent[0] = grid.exponent[1] = grid.exponent[2] = static_cast<int8_t>(Bvh8Grid::kMinExponent);

    const auto childBox = [](const Bvh8Node& n, uint32_t c) noexcept {
        return cyskalyr::Aabb{{n.minX[c], n.minY[c], n.minZ[c]}, {n.maxX[c], n.maxY[c], n.maxZ[c]}};
    };
    const auto hasBox = [](const cyskalyr::Aabb& b) noexcept {
        return b.lower.x <= b.upper.x && b.lower.y <= b.upper.y && b.lower.z <= b.upper.z;
    };
    bool ok = true;
    cyskalyr::Aabb all = cyskalyr::Aabb::empty();
    for (const Bvh8Node& src : in) {
        ok = ok && src.childCount <= 8u;
        for (uint32_t c = 0; c < (std::min)(src.childCount, 8u); ++c) {
            const cyskalyr::Aabb b = childBox(src, c);
            if (std::isnan(b.lower.x) || std::isnan(b.lower.y) || std::isnan(b.lower.z) || std::isnan(b.upper.x)
                || std::isnan(b.upper.y) || std::isnan(b.upper.z)) {
                ok = false;
            } else if (hasBox(b)) {
                all.expand(b.lower);
                all.expand(b.upper);
            }
        }
    }
    if (ok && !all.isEmpty()) {
        ok = makeGrid(all, grid);
    }
    for (size_t idx = 0; idx < in.size(); ++idx) {
        const Bvh8Node& src = in[idx];
        QuantizedBvh8Node& dst = out[idx];
        for (uint32_t c = 0; c < (std::min)(src.childCount, 8u); ++c) {
            const cyskalyr::Aabb b = childBox(src, c);
            if (ok && hasBox(b)) {
                setBox(dst, c, grid, b);
            } else {
                setBoxless(dst, c);
            }
            dst.childRef[c] = src.childRef[c];
        }
    }
    return ok;
}

/// A query box in grid steps, rounded outward.
struct BoxQuery {
    uint16_t lower[3];
    uint16_t upper[3];
};

/// The query box on the grid, clamped to it. False when the box is beside the grid: it then overlaps no box of
/// the tree.
inline bool queryToGrid(const Bvh8Grid& grid, const cyskalyr::Aabb& box, BoxQuery& q) noexcept {
    const float lo[3] = {box.lower.x, box.lower.y, box.lower.z};
    const float hi[3] = {box.upper.x, box.upper.y, box.upper.z};
    const float top = static_cast<float>(Bvh8Grid::kMaxCoordinate);
    for (int a = 0; a < 3; ++a) {
        const float inv = pow2(-grid.exponent[a]);
        float fLo = (lo[a] - grid.origin[a]) * inv;
        float fHi = (hi[a] - grid.origin[a]) * inv;
        if (!(fLo <= top) || !(fHi >= 0.0f)) { // beside the grid, or NaN
            return false;
        }
        fLo = (fLo > 0.0f) ? fLo : 0.0f;
        fHi = (fHi < top) ? fHi : top;
        const uint32_t steps = static_cast<uint32_t>(fHi);
        q.lower[a] = static_cast<uint16_t>(fLo);                                               // floor
        q.upper[a] = static_cast<uint16_t>(steps + ((static_cast<float>(steps) < fHi) ? 1u : 0u)); // ceil
    }
    return true;
}

/// The children of `node` whose stored box overlaps the query box (touching boxes overlap): bit i for child i.
/// Integer comparisons: the same mask on every machine. Unused slots and children without a box never pass
/// (their marker is above every query coordinate). Portable version.
inline uint32_t overlapChildrenPortable(const QuantizedBvh8Node& node, const BoxQuery& q) noexcept {
    uint32_t mask = 0u;
    for (uint32_t i = 0; i < 8u; ++i) {
        const bool hit = node.lower[0][i] <= q.upper[0] && node.upper[0][i] >= q.lower[0]
            && node.lower[1][i] <= q.upper[1] && node.upper[1][i] >= q.lower[1] && node.lower[2][i] <= q.upper[2]
            && node.upper[2][i] >= q.lower[2];
        mask |= (hit ? 1u : 0u) << i;
    }
    return mask;
}

#if CYPHYS_MESH_BVH_SSE2
inline __m128i load16(const uint16_t* p) noexcept {
    return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p));
}

/// The query box, each coordinate eight times.
struct BoxQuerySse2 {
    __m128i lower[3];
    __m128i upper[3];

    explicit BoxQuerySse2(const BoxQuery& q) noexcept {
        for (int a = 0; a < 3; ++a) {
            lower[a] = _mm_set1_epi16(static_cast<short>(q.lower[a]));
            upper[a] = _mm_set1_epi16(static_cast<short>(q.upper[a]));
        }
    }
};

/// overlapChildrenPortable with SSE2, eight children per comparison: a saturated difference is zero exactly
/// where "lower <= queryUpper" (or "queryLower <= upper") holds.
inline uint32_t overlapChildrenSse2(const QuantizedBvh8Node& node, const BoxQuerySse2& q) noexcept {
    __m128i miss = _mm_subs_epu16(load16(node.lower[0]), q.upper[0]);
    miss = _mm_or_si128(miss, _mm_subs_epu16(load16(node.lower[1]), q.upper[1]));
    miss = _mm_or_si128(miss, _mm_subs_epu16(load16(node.lower[2]), q.upper[2]));
    miss = _mm_or_si128(miss, _mm_subs_epu16(q.lower[0], load16(node.upper[0])));
    miss = _mm_or_si128(miss, _mm_subs_epu16(q.lower[1], load16(node.upper[1])));
    miss = _mm_or_si128(miss, _mm_subs_epu16(q.lower[2], load16(node.upper[2])));
    const __m128i hit = _mm_cmpeq_epi16(miss, _mm_setzero_si128());
    return static_cast<uint32_t>(_mm_movemask_epi8(_mm_packs_epi16(hit, _mm_setzero_si128())));
}
#endif

/// The stored boxes of the children as floats, in grid steps (exact: a step count is below 2^16): out[0..2] the
/// lower corners per axis, out[3..5] the upper ones.
inline void childBoxesAsFloats(const QuantizedBvh8Node& node, float out[6][8]) noexcept {
    for (int k = 0; k < 6; ++k) {
        const uint16_t* steps = (k < 3) ? node.lower[k] : node.upper[k - 3];
#if CYPHYS_MESH_BVH_SSE2
        const __m128i zero = _mm_setzero_si128();
        const __m128i v = load16(steps);
        _mm_storeu_ps(out[k], _mm_cvtepi32_ps(_mm_unpacklo_epi16(v, zero)));
        _mm_storeu_ps(out[k] + 4, _mm_cvtepi32_ps(_mm_unpackhi_epi16(v, zero)));
#else
        for (int i = 0; i < 8; ++i) {
            out[k][i] = static_cast<float>(steps[i]);
        }
#endif
    }
}

/// Bit i set when slot i of the node holds a child.
inline uint32_t usedChildren(const QuantizedBvh8Node& node) noexcept {
#if CYPHYS_MESH_BVH_SSE2
    const __m128i unused = _mm_cmpeq_epi16(load16(node.lower[0]), _mm_set1_epi16(-1));
    return ~static_cast<uint32_t>(_mm_movemask_epi8(_mm_packs_epi16(unused, _mm_setzero_si128()))) & 0xFFu;
#else
    return (1u << node.childCount()) - 1u;
#endif
}

/// A ray on the grid of the tree: the same distances along the ray, boxes in steps.
inline cyskalyr::RaySlabs gridSlabsOf(const Bvh8Grid& grid, const cyskalyr::Vec3& origin, const cyskalyr::Vec3& dir) noexcept {
    const float invX = pow2(-grid.exponent[0]);
    const float invY = pow2(-grid.exponent[1]);
    const float invZ = pow2(-grid.exponent[2]);
    cyskalyr::Ray ray;
    ray.origin = {(origin.x - grid.origin[0]) * invX, (origin.y - grid.origin[1]) * invY, (origin.z - grid.origin[2]) * invZ};
    ray.direction = {dir.x * invX, dir.y * invY, dir.z * invZ};
    return cyskalyr::raySlabs(ray);
}

/// True when box queries use the SSE2 node test for this backend request. Resolved once per backend slot (CPU
/// detection is not re-run per query).
bool usesSse2NodeTest(CpuBackend requested) noexcept {
#if CYPHYS_MESH_BVH_SSE2
    constexpr size_t kSlots = static_cast<size_t>(CpuBackend::sve) + 1;
    static const std::array<bool, kSlots> table = []() noexcept {
        std::array<bool, kSlots> t{};
        for (size_t i = 0; i < kSlots; ++i) {
            t[i] = resolveBackend(static_cast<CpuBackend>(i)) != CpuBackend::scalar;
        }
        return t;
    }();
    const size_t slot = static_cast<size_t>(requested);
    return slot < kSlots && table[slot];
#else
    static_cast<void>(requested);
    return false;
#endif
}

/// The query box of a triangle test, loaded once per query.
struct TriangleBoxTest {
    cyskalyr::simd::Float4 lower;
    cyskalyr::simd::Float4 upper;

    explicit TriangleBoxTest(const cyskalyr::Aabb& box) noexcept
        : lower(cyskalyr::simd::load3(&box.lower.x)), upper(cyskalyr::simd::load3(&box.upper.x)) {}

    /// True when the AABB of the triangle overlaps the box (touching boxes overlap), as cyskalyr::overlaps on
    /// the box of the three vertices: the test that decides which triangles a box query reports, on the BVH
    /// path and on the brute-force path. The box is not empty (the query returned before otherwise).
    [[nodiscard]] bool overlaps(const cyskalyr::Vec3* vertices, const MeshTriangle& tri) const noexcept {
        using namespace cyskalyr::simd;
        const Float4 a = load3(&vertices[tri.i0].x);
        const Float4 b = load3(&vertices[tri.i1].x);
        const Float4 c = load3(&vertices[tri.i2].x);
        const Float4 triLower = (min)((min)(a, b), c);
        const Float4 triUpper = (max)((max)(a, b), c);
        return allTrue3(cmpGe(triUpper, lower) & cmpGe(upper, triLower));
    }
};

inline uint32_t childCountOf(const QuantizedBvh8Node& node) noexcept {
    return node.childCount();
}
inline uint32_t childCountOf(const Bvh4Node& node) noexcept {
    return node.childCount;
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
        const uint32_t childCount = childCountOf(node);
        if (childCount > Arity) {
            return false;
        }
        const uint32_t d = (depth[idx] == 0u) ? 1u : depth[idx];
        for (uint32_t c = 0; c < childCount; ++c) {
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

bool Bvh8Grid::valid() const noexcept {
    for (int a = 0; a < 3; ++a) {
        if (!std::isfinite(origin[a]) || exponent[a] < kMinExponent || exponent[a] > kMaxExponent) {
            return false;
        }
    }
    return true;
}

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
      bvh4Nodes_(std::move(bvh4Nodes)),
      bounds_(bounds) {
    finishConstruction(quantizeBvh8(bvh8Nodes, bvh8Nodes_, bvh8Grid_));
}

TriangleMeshShape::TriangleMeshShape(
    std::vector<cyskalyr::Vec3> vertices,
    std::vector<MeshTriangle> triangles,
    std::vector<Vec2> uvs,
    std::vector<QuantizedBvh8Node> bvh8Nodes,
    const Bvh8Grid& bvh8Grid,
    std::vector<Bvh4Node> bvh4Nodes,
    cyskalyr::Aabb bounds)
    : vertices_(std::move(vertices)),
      triangles_(std::move(triangles)),
      uvs_(std::move(uvs)),
      bvh8Nodes_(std::move(bvh8Nodes)),
      bvh8Grid_(bvh8Grid),
      bvh4Nodes_(std::move(bvh4Nodes)),
      bounds_(bounds) {
    bool storable = bvh8Grid_.valid();
    for (const QuantizedBvh8Node& node : bvh8Nodes_) {
        storable = storable && node.slotsWellFormed();
    }
    finishConstruction(storable);
}

void TriangleMeshShape::finishConstruction(bool bvh8Storable) {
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
    uint32_t depth8 = 0;
    uint32_t depth4 = 0;
    bvh8Structured_ = validateWideBvh<8u>(bvh8Nodes_, triangles_.size(), depth8);
    bvh8Usable_ = bvh8Structured_ && bvh8Storable;
    bvh4Usable_ = validateWideBvh<4u>(bvh4Nodes_, triangles_.size(), depth4);
    bvh8Depth_ = bvh8Structured_ ? depth8 : 0u;
    buildEdgeAdjacency();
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
    const float mass = (cyskalyr::max)(vol * density, 1e-6f);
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
    const float tolerance = rayTriangleTolerance(tvec, e1, e2, invDet);
    if (u < -tolerance || u > 1.0f + tolerance) {
        return false;
    }
    const cyskalyr::Vec3 qvec = cyskalyr::cross(tvec, e1);
    const float v = cyskalyr::dot(dir, qvec) * invDet;
    if (v < -tolerance || u + v > 1.0f + tolerance) {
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
        // `intersect` reports used slots only.
        const uint32_t mask = intersect(bestT, node, childT) & ((1u << Arity) - 1u);

        struct HitChild {
            uint32_t ref;
            float t;
        };
        HitChild hits[Arity];
        int hitCount = 0;
        for (uint32_t c = 0; c < Arity; ++c) {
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
                prefetchNode(&nodes[ref]);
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

    // The ray on the grid of the tree: the node tests then read the stored boxes as they are.
    const cyskalyr::RaySlabs slabs = gridSlabsOf(bvh8Grid_, origin, dir);
    static_cast<void>(simdBackend); // CySkalyr picks its own instruction set, with the same results on each

    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};
    const bool complete = traverseRayWide<8u>(
        bvh8Nodes_, bestT,
        [&](float tMax, const QuantizedBvh8Node& node, float* childT) {
            alignas(32) float b[6][8];
            childBoxesAsFloats(node, b);
            uint64_t mask = 0;
            cyskalyr::intersectAabbs(slabs, tMax, {b[0], b[1], b[2], b[3], b[4], b[5]}, childT, &mask, 8u);
            return static_cast<uint32_t>(mask) & usedChildren(node);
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

    const cyskalyr::RaySlabs slabs = slabsOf(origin, dir);
    static_cast<void>(simdBackend); // CySkalyr picks its own instruction set, with the same results on each

    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};
    const bool complete = traverseRayWide<4u>(
        bvh4Nodes_, bestT,
        [&](float tMax, const Bvh4Node& node, float* childT) {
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
    const cyskalyr::Vec3* vertices = vertices_.data();
    const TriangleBoxTest test(queryBox);
    for (uint32_t i = 0; i < static_cast<uint32_t>(triangles_.size()); ++i) {
        if (test.overlaps(vertices, triangles_[i])) {
            fn(i);
        }
    }
}

void TriangleMeshShape::castBoxLocal(
    const cyskalyr::Aabb& box,
    const cyskalyr::Vec3& displacement,
    float maxFraction,
    FunctionRef<float(uint32_t triIndex)> callback) const {
    if (triangles_.empty()) {
        return;
    }
    const BoxSweep sweep(box, displacement, BoxSweep::reachOf(bounds_));
    float best = maxFraction;
    const auto visit = [&](uint32_t triIdx) {
        const MeshTriangle& tri = triangles_[triIdx];
        cyskalyr::Aabb triBox = cyskalyr::Aabb::fromPoint(vertices_[tri.i0]);
        triBox.expand(vertices_[tri.i1]);
        triBox.expand(vertices_[tri.i2]);
        if (sweep.over(triBox, best).hit) {
            best = (cyskalyr::min)(best, callback(triIdx));
        }
    };
    const auto bruteForce = [&] {
        for (uint32_t i = 0; i < static_cast<uint32_t>(triangles_.size()); ++i) {
            visit(i);
        }
    };
    if (!bvh8Usable_) {
        bruteForce();
        return;
    }

    // The same path on the grid of the tree, for the stored boxes as they are.
    const cyskalyr::Vec3 toGrid{pow2(-bvh8Grid_.exponent[0]), pow2(-bvh8Grid_.exponent[1]), pow2(-bvh8Grid_.exponent[2])};
    const cyskalyr::Vec3 gridOrigin{bvh8Grid_.origin[0], bvh8Grid_.origin[1], bvh8Grid_.origin[2]};
    constexpr float kTop = static_cast<float>(Bvh8Grid::kMaxCoordinate);
    const BoxSweep onGrid({(box.lower - gridOrigin) * toGrid, (box.upper - gridOrigin) * toGrid}, displacement * toGrid,
                          {kTop, kTop, kTop});
    const float half[3] = {onGrid.half.x, onGrid.half.y, onGrid.half.z};

    // Nodes and leaves wait together, the nearest on top. A pop pushes at most eight: the bound of the ray traversal.
    struct StackItem {
        uint32_t ref;
        float entry;
    };
    StackItem stack[kTraversalStackSize];
    int sp = 0;
    stack[sp++] = StackItem{0u, 0.0f};
    while (sp > 0) {
        const StackItem item = stack[--sp];
        if (item.entry > best) {
            continue;
        }
        if (Bvh8Node::isLeaf(item.ref)) {
            const uint32_t first = Bvh8Node::leafFirst(item.ref);
            const uint32_t count = Bvh8Node::leafCount(item.ref);
            for (uint32_t k = 0; k < count; ++k) {
                visit(first + k);
            }
            continue;
        }
        const QuantizedBvh8Node& node = bvh8Nodes_[item.ref];
        alignas(32) float b[6][8];
        childBoxesAsFloats(node, b);
        for (int a = 0; a < 3; ++a) {
            for (int c = 0; c < 8; ++c) {
                b[a][c] -= half[a];
                b[a + 3][c] += half[a];
            }
        }
        alignas(32) float entry[8] = {};
        uint64_t hits = 0;
        cyskalyr::intersectAabbs(onGrid.path, best, {b[0], b[1], b[2], b[3], b[4], b[5]}, entry, &hits, 8u);
        uint32_t mask = static_cast<uint32_t>(hits) & usedChildren(node);
        const int firstPushed = sp;
        while (mask != 0u) {
            const uint32_t c = static_cast<uint32_t>(std::countr_zero(mask));
            mask &= mask - 1u;
            if (sp >= kTraversalStackSize) { // cannot happen after validation
                bruteForce();
                return;
            }
            // Insertion, the farthest at the bottom.
            int at = sp++;
            while (at > firstPushed && stack[at - 1].entry < entry[c]) {
                stack[at] = stack[at - 1];
                --at;
            }
            stack[at] = StackItem{node.childRef[c], entry[c]};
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

    BoxQuery q;
    if (!queryToGrid(bvh8Grid_, queryBox, q)) {
        return;
    }
    const TriangleBoxTest test(queryBox);
    const bool sse2 = usesSse2NodeTest(simdBackend);
#if CYPHYS_MESH_BVH_SSE2
    const BoxQuerySse2 wide(q);
#else
    static_cast<void>(sse2);
#endif
    const cyskalyr::Vec3* vertices = vertices_.data();
    const MeshTriangle* triangles = triangles_.data();

    uint32_t stack[kTraversalStackSize];
    int sp = 0;
    stack[sp++] = 0u;

    while (sp > 0) {
        const QuantizedBvh8Node& node = bvh8Nodes_[stack[--sp]];
#if CYPHYS_MESH_BVH_SSE2
        uint32_t mask = sse2 ? overlapChildrenSse2(node, wide) : overlapChildrenPortable(node, q);
#else
        uint32_t mask = overlapChildrenPortable(node, q);
#endif
        while (mask != 0u) {
            const uint32_t c = static_cast<uint32_t>(std::countr_zero(mask));
            mask &= mask - 1u;
            const uint32_t ref = node.childRef[c];
            if (Bvh8Node::isLeaf(ref)) {
                // The stored box of the leaf only says the triangles are worth a look: each one answers for itself.
                const uint32_t first = Bvh8Node::leafFirst(ref);
                const uint32_t count = Bvh8Node::leafCount(ref);
                for (uint32_t k = 0; k < count; ++k) {
                    if (test.overlaps(vertices, triangles[first + k])) {
                        callback(first + k);
                    }
                }
            } else {
                // Validation bounds the stack (depth * 7 + 1 <= kTraversalStackSize), so this cannot fail;
                // it is checked anyway and never drops a subtree: the query restarts on the exact brute-force path.
                if (sp < kTraversalStackSize) {
                    prefetchNode(&bvh8Nodes_[ref]);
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
    if (bvh8Structured_) {
        // A new grid from the new bounds, which contain every triangle. A leaf stores the box of its triangles;
        // an internal child the union of the boxes its node stores, which is exact on the grid.
        Bvh8Grid grid;
        const bool stored = makeGrid(bounds_, grid);
        if (stored) {
            for (size_t idx = bvh8Nodes_.size(); idx-- > 0;) {
                QuantizedBvh8Node& node = bvh8Nodes_[idx];
                const uint32_t childCount = node.childCount();
                for (uint32_t c = 0; c < childCount; ++c) {
                    const uint32_t ref = node.childRef[c];
                    if (Bvh8Node::isLeaf(ref)) {
                        const cyskalyr::Aabb cb = leafBounds(Bvh8Node::leafFirst(ref), Bvh8Node::leafCount(ref));
                        if (cb.isEmpty()) {
                            setBoxless(node, c);
                        } else {
                            setBox(node, c, grid, cb);
                        }
                        continue;
                    }
                    const QuantizedBvh8Node& child = bvh8Nodes_[ref];
                    const uint32_t grandChildren = child.childCount();
                    uint16_t lo[3] = {0xFFFFu, 0xFFFFu, 0xFFFFu};
                    uint16_t hi[3] = {0u, 0u, 0u};
                    bool any = false;
                    for (uint32_t gc = 0; gc < grandChildren; ++gc) {
                        if (isBoxless(child, gc)) {
                            continue;
                        }
                        any = true;
                        for (int a = 0; a < 3; ++a) {
                            lo[a] = (std::min)(lo[a], child.lower[a][gc]);
                            hi[a] = (std::max)(hi[a], child.upper[a][gc]);
                        }
                    }
                    if (!any) {
                        setBoxless(node, c);
                        continue;
                    }
                    for (int a = 0; a < 3; ++a) {
                        node.lower[a][c] = lo[a];
                        node.upper[a][c] = hi[a];
                    }
                }
            }
            bvh8Grid_ = grid;
        }
        bvh8Usable_ = stored;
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
