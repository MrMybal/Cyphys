#include <CyInsightLib/Macros.hpp>
#include "cyphys/cook/BvhCooker.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <new>
#include <numeric>
#include <utility>
#include <vector>

namespace cyphys::cook {

namespace {

struct Bvh2Node {
    cyskalyr::Aabb bounds = cyskalyr::Aabb::empty();
    uint32_t left = 0;
    uint32_t right = 0;
    uint32_t firstTri = 0;
    uint32_t triCount = 0;

    [[nodiscard]] bool isLeaf() const noexcept { return triCount > 0; }
};

struct TriBuildInfo {
    uint32_t originalIdx = 0;
    cyskalyr::Aabb bounds = cyskalyr::Aabb::empty();
    cyskalyr::Vec3 centroid = cyskalyr::Vec3::zero();
};

/// Beyond this BVH2 depth the builder stops using SAH and switches to balanced median splits, so the
/// remaining subtree (<= 2^24 triangles) adds at most 24 more levels: total BVH2 internal depth <= 54.
/// The breadth-first wide collapse (fallback below) consumes >= 3 BVH2 levels per BVH8 level and
/// >= 2 per BVH4 level, i.e. BVH8 depth <= 18 = kMaxBvh8Depth and BVH4 depth <= 27 <= kMaxBvh4Depth.
constexpr uint32_t kSahMaxDepth = 30;

void sortByLongestAxis(std::vector<TriBuildInfo>& tris, uint32_t start, uint32_t count, const cyskalyr::Vec3& cSize) {
    // Ties between axes prefer right (Y), then up (Z), then forward (X).
    int axis = 1;
    if (cSize.z > cSize.y && cSize.z >= cSize.x) axis = 2;
    else if (cSize.x > cSize.y && cSize.x > cSize.z) axis = 0;
    std::stable_sort(
        tris.begin() + static_cast<ptrdiff_t>(start),
        tris.begin() + static_cast<ptrdiff_t>(start + count),
        [&](const TriBuildInfo& a, const TriBuildInfo& b) {
            if (a.centroid[axis] != b.centroid[axis]) return a.centroid[axis] < b.centroid[axis];
            return a.originalIdx < b.originalIdx;
        });
}

uint32_t buildBvh2Recursive(
    std::vector<Bvh2Node>& nodes,
    std::vector<TriBuildInfo>& tris,
    uint32_t start,
    uint32_t count,
    uint32_t maxLeafTriangles,
    uint32_t depth) {
    const uint32_t nodeIdx = static_cast<uint32_t>(nodes.size());
    nodes.emplace_back();

    cyskalyr::Aabb bounds = cyskalyr::Aabb::empty();
    cyskalyr::Aabb centroidBounds = cyskalyr::Aabb::empty();
    for (uint32_t i = 0; i < count; ++i) {
        bounds.expand(tris[start + i].bounds);
        centroidBounds.expand(tris[start + i].centroid);
    }
    nodes[nodeIdx].bounds = bounds;

    if (count <= maxLeafTriangles) {
        nodes[nodeIdx].firstTri = start;
        nodes[nodeIdx].triCount = count;
        return nodeIdx;
    }

    const cyskalyr::Vec3 cSize = centroidBounds.size();
    uint32_t leftCount = count / 2;

    if (depth >= kSahMaxDepth) {
        // Depth guard: balanced median split (bounded recursion & bounded wide-BVH depth).
        sortByLongestAxis(tris, start, count, cSize);
    } else {
        // 8-bin Surface Area Heuristic across all 3 axes (strictly deterministic).
        constexpr int kBins = 8;
        float bestCost = std::numeric_limits<float>::max();
        int bestAxis = -1;
        int bestSplitBin = -1;

        const float parentArea = (cyskalyr::max)(bounds.surfaceArea(), 1e-4f); // cm^2

        constexpr int kAxisOrder[3] = {1, 2, 0}; // equal costs prefer right (Y), then up (Z), then forward (X)
        for (const int axis : kAxisOrder) {
            if (cSize[axis] <= 1e-4f) { // cm
                continue;
            }
            struct Bin {
                cyskalyr::Aabb bounds = cyskalyr::Aabb::empty();
                uint32_t count = 0;
            };
            std::array<Bin, kBins> bins{};
            const float scale = static_cast<float>(kBins) / cSize[axis];

            for (uint32_t i = 0; i < count; ++i) {
                int b = static_cast<int>((tris[start + i].centroid[axis] - centroidBounds.lower[axis]) * scale);
                b = (std::max)(0, (std::min)(kBins - 1, b));
                bins[static_cast<size_t>(b)].bounds.expand(tris[start + i].bounds);
                bins[static_cast<size_t>(b)].count += 1;
            }

            std::array<cyskalyr::Aabb, kBins - 1> leftBounds{};
            std::array<uint32_t, kBins - 1> leftCounts{};
            cyskalyr::Aabb accL = cyskalyr::Aabb::empty();
            uint32_t cntL = 0;
            for (int b = 0; b < kBins - 1; ++b) {
                accL.expand(bins[static_cast<size_t>(b)].bounds);
                cntL += bins[static_cast<size_t>(b)].count;
                leftBounds[static_cast<size_t>(b)] = accL;
                leftCounts[static_cast<size_t>(b)] = cntL;
            }

            cyskalyr::Aabb accR = cyskalyr::Aabb::empty();
            uint32_t cntR = 0;
            for (int b = kBins - 2; b >= 0; --b) {
                accR.expand(bins[static_cast<size_t>(b + 1)].bounds);
                cntR += bins[static_cast<size_t>(b + 1)].count;
                const uint32_t lc = leftCounts[static_cast<size_t>(b)];
                if (lc == 0 || cntR == 0) continue;
                const float cost = (leftBounds[static_cast<size_t>(b)].surfaceArea() * static_cast<float>(lc)
                    + accR.surfaceArea() * static_cast<float>(cntR)) / parentArea;
                if (cost < bestCost) {
                    bestCost = cost;
                    bestAxis = axis;
                    bestSplitBin = b;
                }
            }
        }

        if (bestAxis >= 0) {
            const float splitPos = centroidBounds.lower[bestAxis]
                + cSize[bestAxis] * (static_cast<float>(bestSplitBin + 1) / static_cast<float>(kBins));
            auto midIt = std::stable_partition(
                tris.begin() + static_cast<ptrdiff_t>(start),
                tris.begin() + static_cast<ptrdiff_t>(start + count),
                [&](const TriBuildInfo& ti) { return ti.centroid[bestAxis] < splitPos; });
            const uint32_t part = static_cast<uint32_t>(midIt - (tris.begin() + static_cast<ptrdiff_t>(start)));
            if (part > 0 && part < count) {
                leftCount = part;
            }
        } else {
            // Fallback: sort by longest axis and split in half.
            sortByLongestAxis(tris, start, count, cSize);
        }
    }

    const uint32_t leftIdx = buildBvh2Recursive(nodes, tris, start, leftCount, maxLeafTriangles, depth + 1u);
    const uint32_t rightIdx = buildBvh2Recursive(nodes, tris, start + leftCount, count - leftCount, maxLeafTriangles, depth + 1u);
    nodes[nodeIdx].left = leftIdx;
    nodes[nodeIdx].right = rightIdx;
    nodes[nodeIdx].triCount = 0;
    return nodeIdx;
}

enum class CollapseMode : uint8_t {
    /// Greedily opens the internal child with the largest surface area (best traversal quality).
    LargestArea,
    /// Opens children level by level (guarantees >= log2(Width) BVH2 levels per wide level).
    BreadthFirst,
};

/// Collapses the BVH2 subtree rooted at `bvh2Idx` into `wideNodes` (pre-order: parent index < child
/// index). Returns the depth (in wide nodes) of the produced subtree.
template <size_t Width, typename WideNode>
uint32_t collapseBvhRecursive(
    const std::vector<Bvh2Node>& bvh2,
    uint32_t bvh2Idx,
    std::vector<WideNode>& wideNodes,
    CollapseMode mode) {
    const uint32_t outIdx = static_cast<uint32_t>(wideNodes.size());
    wideNodes.emplace_back();

    std::array<uint32_t, Width> children{};
    std::array<uint32_t, Width> levels{};
    size_t childCount = 0;
    if (bvh2[bvh2Idx].isLeaf()) {
        children[childCount++] = bvh2Idx;
    } else {
        children[childCount] = bvh2[bvh2Idx].left;
        levels[childCount++] = 1u;
        children[childCount] = bvh2[bvh2Idx].right;
        levels[childCount++] = 1u;
    }

    while (childCount < Width) {
        size_t expandPos = childCount;
        if (mode == CollapseMode::LargestArea) {
            float maxArea = -1.0f;
            for (size_t i = 0; i < childCount; ++i) {
                const Bvh2Node& cn = bvh2[children[i]];
                if (!cn.isLeaf()) {
                    const float area = cn.bounds.surfaceArea();
                    if (area > maxArea) {
                        maxArea = area;
                        expandPos = i;
                    }
                }
            }
        } else {
            uint32_t minLevel = std::numeric_limits<uint32_t>::max();
            for (size_t i = 0; i < childCount; ++i) {
                if (!bvh2[children[i]].isLeaf() && levels[i] < minLevel) {
                    minLevel = levels[i];
                    expandPos = i;
                }
            }
        }
        if (expandPos == childCount) {
            break;
        }
        const Bvh2Node& expanded = bvh2[children[expandPos]];
        const uint32_t lvl = levels[expandPos] + 1u;
        children[expandPos] = expanded.left;
        levels[expandPos] = lvl;
        children[childCount] = expanded.right;
        levels[childCount] = lvl;
        ++childCount;
    }

    uint32_t subDepth = 0;
    wideNodes[outIdx].childCount = static_cast<uint32_t>(childCount);
    for (size_t i = 0; i < Width; ++i) {
        if (i < childCount) {
            const Bvh2Node& c = bvh2[children[i]];
            wideNodes[outIdx].minX[i] = c.bounds.lower.x;
            wideNodes[outIdx].minY[i] = c.bounds.lower.y;
            wideNodes[outIdx].minZ[i] = c.bounds.lower.z;
            wideNodes[outIdx].maxX[i] = c.bounds.upper.x;
            wideNodes[outIdx].maxY[i] = c.bounds.upper.y;
            wideNodes[outIdx].maxZ[i] = c.bounds.upper.z;
            if (c.isLeaf()) {
                wideNodes[outIdx].childRef[i] = Bvh8Node::makeLeaf(c.firstTri, c.triCount);
            } else {
                uint32_t childDepth = 0;
                const uint32_t subIdx = static_cast<uint32_t>(wideNodes.size());
                childDepth = collapseBvhRecursive<Width, WideNode>(bvh2, children[i], wideNodes, mode);
                wideNodes[outIdx].childRef[i] = subIdx;
                subDepth = (std::max)(subDepth, childDepth);
            }
        } else {
            // Degenerate empty slot (guaranteed ray miss)
            wideNodes[outIdx].minX[i] = 1e30f;
            wideNodes[outIdx].minY[i] = 1e30f;
            wideNodes[outIdx].minZ[i] = 1e30f;
            wideNodes[outIdx].maxX[i] = -1e30f;
            wideNodes[outIdx].maxY[i] = -1e30f;
            wideNodes[outIdx].maxZ[i] = -1e30f;
            wideNodes[outIdx].childRef[i] = 0;
        }
    }

    return subDepth + 1u;
}

/// Collapses into a wide BVH whose depth never exceeds `maxDepth`: tries the SAH-quality greedy
/// collapse first and falls back to the depth-bounded breadth-first collapse if needed.
template <size_t Width, typename WideNode>
bool collapseBvhBounded(const std::vector<Bvh2Node>& bvh2, std::vector<WideNode>& out, uint32_t maxDepth) {
    out.clear();
    if (collapseBvhRecursive<Width, WideNode>(bvh2, 0, out, CollapseMode::LargestArea) <= maxDepth) {
        return true;
    }
    out.clear();
    return collapseBvhRecursive<Width, WideNode>(bvh2, 0, out, CollapseMode::BreadthFirst) <= maxDepth;
}

void computeActiveEdges(
    const std::vector<cyskalyr::Vec3>& vertices,
    std::vector<MeshTriangle>& triangles,
    float angleThresholdRad) {
    struct EdgeAdj {
        uint32_t lo = 0;
        uint32_t hi = 0;
        uint32_t triIdx = 0;
        uint32_t oppVertex = 0;
        uint8_t localEdge = 0;
    };

    // Sorted edge list (replaces std::map<pair, vector>): ordering by (lo, hi, triIdx, localEdge)
    // reproduces the former map iteration + insertion order exactly.
    std::vector<EdgeAdj> edges;
    edges.reserve(triangles.size() * 3);
    for (uint32_t t = 0; t < static_cast<uint32_t>(triangles.size()); ++t) {
        const auto& tri = triangles[t];
        const uint32_t v[3] = {tri.i0, tri.i1, tri.i2};
        for (uint8_t e = 0; e < 3; ++e) {
            const uint32_t a = v[e];
            const uint32_t b = v[(e + 1) % 3];
            edges.push_back(EdgeAdj{(std::min)(a, b), (std::max)(a, b), t, v[(e + 2) % 3], e});
        }
    }
    std::sort(edges.begin(), edges.end(), [](const EdgeAdj& x, const EdgeAdj& y) {
        if (x.lo != y.lo) return x.lo < y.lo;
        if (x.hi != y.hi) return x.hi < y.hi;
        if (x.triIdx != y.triIdx) return x.triIdx < y.triIdx;
        return x.localEdge < y.localEdge;
    });

    const float sinThresh = cyskalyr::sin((cyskalyr::max)(angleThresholdRad, 1e-4f));

    for (auto& tri : triangles) {
        tri.activeEdges = 0x7u; // default all active (boundary edges stay active)
    }

    const auto triNormal = [&](uint32_t ti) -> cyskalyr::Vec3 {
        const auto& tr = triangles[ti];
        return cyskalyr::normalizeOr(cyskalyr::cross(vertices[tr.i1] - vertices[tr.i0], vertices[tr.i2] - vertices[tr.i0]), cyskalyr::Vec3::zero(), 1e-6f);
    };

    for (size_t i = 0; i < edges.size();) {
        size_t j = i + 1;
        while (j < edges.size() && edges[j].lo == edges[i].lo && edges[j].hi == edges[i].hi) {
            ++j;
        }
        if (j - i == 2) { // manifold interior edge (boundary / non-manifold edges stay active)
            const EdgeAdj& a = edges[i];
            const EdgeAdj& b = edges[i + 1];

            const cyskalyr::Vec3 nA = triNormal(a.triIdx);
            const cyskalyr::Vec3 nB = triNormal(b.triIdx);
            const cyskalyr::Vec3& vEdge0 = vertices[a.lo];

            // Check whether b's opposite vertex lies strictly behind a's plane (convex ridge).
            // If opposite vertex is coplanar or in front (flat seam or concave valley), mark edge INACTIVE!
            const cyskalyr::Vec3 toOppB = cyskalyr::normalizeOr(vertices[b.oppVertex] - vEdge0, cyskalyr::Vec3::zero(), 1e-6f);
            const cyskalyr::Vec3 toOppA = cyskalyr::normalizeOr(vertices[a.oppVertex] - vEdge0, cyskalyr::Vec3::zero(), 1e-6f);
            const bool convexForA = cyskalyr::dot(nA, toOppB) < -sinThresh;
            const bool convexForB = cyskalyr::dot(nB, toOppA) < -sinThresh;

            if (!convexForA) {
                triangles[a.triIdx].activeEdges &= static_cast<uint8_t>(~(1u << a.localEdge));
            }
            if (!convexForB) {
                triangles[b.triIdx].activeEdges &= static_cast<uint8_t>(~(1u << b.localEdge));
            }
        }
        i = j;
    }
}

Result<std::shared_ptr<TriangleMeshShape>> cookTriangleMeshImpl(
    const MeshInput& input,
    const BvhCookParams& params) {
    using R = Result<std::shared_ptr<TriangleMeshShape>>;
    if (input.vertices.empty() || input.indices.size() < 3 || (input.indices.size() % 3) != 0) {
        return R::Error(StatusCode::InvalidArgument, "Invalid triangle mesh input");
    }
    if (input.vertices.size() > static_cast<size_t>(std::numeric_limits<uint32_t>::max())) {
        return R::Error(StatusCode::CapacityExceeded, "Triangle mesh has too many vertices (> 2^32 - 1)");
    }
    if (input.indices.size() / 3 > static_cast<size_t>(kMaxBvhTriangles)) {
        return R::Error(StatusCode::CapacityExceeded,
            "Triangle mesh has too many triangles (BVH leaves address at most 2^24 triangles)");
    }

    const uint32_t vertCount = static_cast<uint32_t>(input.vertices.size());
    const uint32_t triCount = static_cast<uint32_t>(input.indices.size() / 3);
    const bool hasMats = (input.triangleMaterialSlots.size() == triCount);
    const bool hasFlags = (input.triangleSurfaceFlags.size() == triCount);
    const bool hasUvs = (input.uvs.size() == input.vertices.size());

    std::vector<TriBuildInfo> buildTris;
    buildTris.reserve(triCount);
    cyskalyr::Aabb meshBounds = cyskalyr::Aabb::empty();

    for (uint32_t t = 0; t < triCount; ++t) {
        const uint32_t i0 = input.indices[t * 3 + 0];
        const uint32_t i1 = input.indices[t * 3 + 1];
        const uint32_t i2 = input.indices[t * 3 + 2];
        if (i0 >= vertCount || i1 >= vertCount || i2 >= vertCount) {
            return R::Error(StatusCode::InvalidArgument, "Triangle index out of bounds");
        }
        const cyskalyr::Vec3& v0 = input.vertices[i0];
        const cyskalyr::Vec3& v1 = input.vertices[i1];
        const cyskalyr::Vec3& v2 = input.vertices[i2];
        if (!cyskalyr::isFinite(v0) || !cyskalyr::isFinite(v1) || !cyskalyr::isFinite(v2)) {
            return R::Error(StatusCode::InvalidArgument, "Non-finite triangle vertex");
        }
        cyskalyr::Aabb tb = cyskalyr::Aabb::empty();
        tb.expand(v0);
        tb.expand(v1);
        tb.expand(v2);
        meshBounds.expand(tb);

        TriBuildInfo info{};
        info.originalIdx = t;
        info.bounds = tb;
        info.centroid = (v0 + v1 + v2) * (1.0f / 3.0f);
        buildTris.push_back(info);
    }

    const uint32_t maxLeaf = (std::max)(1u, (std::min)(127u, params.maxLeafTriangles));
    std::vector<Bvh2Node> bvh2;
    bvh2.reserve(static_cast<size_t>(triCount) * 2);
    buildBvh2Recursive(bvh2, buildTris, 0, triCount, maxLeaf, 0u);

    // Reorder triangles according to BVH leaf order.
    std::vector<MeshTriangle> orderedTris;
    orderedTris.reserve(triCount);
    for (uint32_t i = 0; i < triCount; ++i) {
        const uint32_t orig = buildTris[i].originalIdx;
        MeshTriangle mt{};
        mt.i0 = input.indices[orig * 3 + 0];
        mt.i1 = input.indices[orig * 3 + 1];
        mt.i2 = input.indices[orig * 3 + 2];
        mt.activeEdges = 0x7u;
        mt.surfaceFlags = hasFlags ? input.triangleSurfaceFlags[orig] : 0u;
        mt.materialSlotId = hasMats ? input.triangleMaterialSlots[orig] : 0u;
        orderedTris.push_back(mt);
    }

    computeActiveEdges(input.vertices, orderedTris, params.activeEdgeAngleThresholdRad);

    std::vector<Bvh8Node> bvh8;
    bvh8.reserve(bvh2.size() / 2 + 1);
    std::vector<Bvh4Node> bvh4;
    bvh4.reserve(bvh2.size() / 2 + 1);
    if (!collapseBvhBounded<8, Bvh8Node>(bvh2, bvh8, kMaxBvh8Depth)
        || !collapseBvhBounded<4, Bvh4Node>(bvh2, bvh4, kMaxBvh4Depth)) {
        return R::Error(StatusCode::InternalError, "BVH depth exceeds traversal stack guarantee");
    }

    std::vector<Vec2> uvs = hasUvs ? input.uvs : std::vector<Vec2>{};
    auto shape = std::make_shared<TriangleMeshShape>(
        input.vertices,
        std::move(orderedTris),
        std::move(uvs),
        std::move(bvh8),
        std::move(bvh4),
        meshBounds);
    shape->setFlags(params.shapeFlags);
    return R::Ok(std::move(shape));
}

} // namespace

Result<std::shared_ptr<TriangleMeshShape>> cookTriangleMesh(
    const MeshInput& input,
    const BvhCookParams& params) {
    CYI_SCOPE("Cyphys/Cook/triangleMesh");
    try {
        return cookTriangleMeshImpl(input, params);
    } catch (const std::bad_alloc&) {
        return Result<std::shared_ptr<TriangleMeshShape>>::Error(StatusCode::OutOfMemory, "Out of memory");
    }
}

} // namespace cyphys::cook
