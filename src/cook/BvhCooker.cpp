#include "cyphys/cook/BvhCooker.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

namespace cyphys::cook {

namespace {

struct Bvh2Node {
    Aabb3f bounds = Aabb3f::empty();
    uint32_t left = 0;
    uint32_t right = 0;
    uint32_t firstTri = 0;
    uint32_t triCount = 0;

    [[nodiscard]] bool isLeaf() const noexcept { return triCount > 0; }
};

struct TriBuildInfo {
    uint32_t originalIdx = 0;
    Aabb3f bounds = Aabb3f::empty();
    Vec3 centroid = Vec3::zero();
};

uint32_t buildBvh2Recursive(
    std::vector<Bvh2Node>& nodes,
    std::vector<TriBuildInfo>& tris,
    uint32_t start,
    uint32_t count,
    uint32_t maxLeafTriangles) {
    const uint32_t nodeIdx = static_cast<uint32_t>(nodes.size());
    nodes.emplace_back();

    Aabb3f bounds = Aabb3f::empty();
    Aabb3f centroidBounds = Aabb3f::empty();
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

    // 8-bin Surface Area Heuristic across all 3 axes (strictly deterministic).
    constexpr int kBins = 8;
    float bestCost = std::numeric_limits<float>::max();
    int bestAxis = -1;
    int bestSplitBin = -1;

    const float parentArea = math::max(bounds.surfaceArea(), 1e-8f);
    const Vec3 cSize = centroidBounds.size();

    for (int axis = 0; axis < 3; ++axis) {
        if (cSize[axis] <= 1e-6f) {
            continue;
        }
        struct Bin {
            Aabb3f bounds = Aabb3f::empty();
            uint32_t count = 0;
        };
        std::array<Bin, kBins> bins{};
        const float scale = static_cast<float>(kBins) / cSize[axis];

        for (uint32_t i = 0; i < count; ++i) {
            int b = static_cast<int>((tris[start + i].centroid[axis] - centroidBounds.min[axis]) * scale);
            b = (std::max)(0, (std::min)(kBins - 1, b));
            bins[static_cast<size_t>(b)].bounds.expand(tris[start + i].bounds);
            bins[static_cast<size_t>(b)].count += 1;
        }

        std::array<Aabb3f, kBins - 1> leftBounds{};
        std::array<uint32_t, kBins - 1> leftCounts{};
        Aabb3f accL = Aabb3f::empty();
        uint32_t cntL = 0;
        for (int b = 0; b < kBins - 1; ++b) {
            accL.expand(bins[static_cast<size_t>(b)].bounds);
            cntL += bins[static_cast<size_t>(b)].count;
            leftBounds[static_cast<size_t>(b)] = accL;
            leftCounts[static_cast<size_t>(b)] = cntL;
        }

        Aabb3f accR = Aabb3f::empty();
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

    uint32_t leftCount = count / 2;
    if (bestAxis >= 0) {
        const float splitPos = centroidBounds.min[bestAxis]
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
        int axis = 0;
        if (cSize.y > cSize.x && cSize.y >= cSize.z) axis = 1;
        else if (cSize.z > cSize.x && cSize.z > cSize.y) axis = 2;
        std::stable_sort(
            tris.begin() + static_cast<ptrdiff_t>(start),
            tris.begin() + static_cast<ptrdiff_t>(start + count),
            [&](const TriBuildInfo& a, const TriBuildInfo& b) {
                if (a.centroid[axis] != b.centroid[axis]) return a.centroid[axis] < b.centroid[axis];
                return a.originalIdx < b.originalIdx;
            });
    }

    const uint32_t leftIdx = buildBvh2Recursive(nodes, tris, start, leftCount, maxLeafTriangles);
    const uint32_t rightIdx = buildBvh2Recursive(nodes, tris, start + leftCount, count - leftCount, maxLeafTriangles);
    nodes[nodeIdx].left = leftIdx;
    nodes[nodeIdx].right = rightIdx;
    nodes[nodeIdx].triCount = 0;
    return nodeIdx;
}

template <size_t Width, typename WideNode>
uint32_t collapseBvhRecursive(
    const std::vector<Bvh2Node>& bvh2,
    uint32_t bvh2Idx,
    std::vector<WideNode>& wideNodes) {
    const uint32_t outIdx = static_cast<uint32_t>(wideNodes.size());
    wideNodes.emplace_back();

    std::vector<uint32_t> children;
    children.reserve(Width);
    if (bvh2[bvh2Idx].isLeaf()) {
        children.push_back(bvh2Idx);
    } else {
        children.push_back(bvh2[bvh2Idx].left);
        children.push_back(bvh2[bvh2Idx].right);
    }

    // Greedily expand internal child with largest surface area until Width slots are filled.
    while (children.size() < Width) {
        size_t expandPos = children.size();
        float maxArea = -1.0f;
        for (size_t i = 0; i < children.size(); ++i) {
            const Bvh2Node& cn = bvh2[children[i]];
            if (!cn.isLeaf()) {
                const float area = cn.bounds.surfaceArea();
                if (area > maxArea) {
                    maxArea = area;
                    expandPos = i;
                }
            }
        }
        if (expandPos == children.size()) {
            break;
        }
        const Bvh2Node& expanded = bvh2[children[expandPos]];
        children[expandPos] = expanded.left;
        children.push_back(expanded.right);
    }

    wideNodes[outIdx].childCount = static_cast<uint32_t>(children.size());
    for (size_t i = 0; i < Width; ++i) {
        if (i < children.size()) {
            const Bvh2Node& c = bvh2[children[i]];
            wideNodes[outIdx].minX[i] = c.bounds.min.x;
            wideNodes[outIdx].minY[i] = c.bounds.min.y;
            wideNodes[outIdx].minZ[i] = c.bounds.min.z;
            wideNodes[outIdx].maxX[i] = c.bounds.max.x;
            wideNodes[outIdx].maxY[i] = c.bounds.max.y;
            wideNodes[outIdx].maxZ[i] = c.bounds.max.z;
            if (c.isLeaf()) {
                wideNodes[outIdx].childRef[i] = Bvh8Node::makeLeaf(c.firstTri, c.triCount);
            } else {
                const uint32_t subIdx = collapseBvhRecursive<Width, WideNode>(bvh2, children[i], wideNodes);
                wideNodes[outIdx].childRef[i] = subIdx;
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

    return outIdx;
}

void computeActiveEdges(
    const std::vector<Vec3>& vertices,
    std::vector<MeshTriangle>& triangles,
    float angleThresholdRad) {
    struct EdgeAdj {
        uint32_t triIdx = 0;
        uint8_t localEdge = 0;
        uint32_t oppVertex = 0;
    };

    std::map<std::pair<uint32_t, uint32_t>, std::vector<EdgeAdj>> edgeMap;
    for (uint32_t t = 0; t < static_cast<uint32_t>(triangles.size()); ++t) {
        const auto& tri = triangles[t];
        const uint32_t v[3] = {tri.i0, tri.i1, tri.i2};
        for (uint8_t e = 0; e < 3; ++e) {
            const uint32_t a = v[e];
            const uint32_t b = v[(e + 1) % 3];
            const uint32_t opp = v[(e + 2) % 3];
            const auto key = std::make_pair((std::min)(a, b), (std::max)(a, b));
            edgeMap[key].push_back(EdgeAdj{t, e, opp});
        }
    }

    const float sinThresh = math::detSin(math::max(angleThresholdRad, 1e-4f));

    for (auto& tri : triangles) {
        tri.activeEdges = 0x7u; // default all active (boundary edges stay active)
    }

    for (const auto& [edgeKey, adjList] : edgeMap) {
        if (adjList.size() != 2) {
            continue; // boundary or non-manifold -> keep active
        }
        const auto& a = adjList[0];
        const auto& b = adjList[1];

        const auto triNormal = [&](uint32_t ti) -> Vec3 {
            const auto& tr = triangles[ti];
            return (vertices[tr.i1] - vertices[tr.i0]).cross(vertices[tr.i2] - vertices[tr.i0]).normalized();
        };

        const Vec3 nA = triNormal(a.triIdx);
        const Vec3 nB = triNormal(b.triIdx);
        const Vec3& vEdge0 = vertices[edgeKey.first];

        // Check whether b's opposite vertex lies strictly behind a's plane (convex ridge).
        // If opposite vertex is coplanar or in front (flat seam or concave valley), mark edge INACTIVE!
        const Vec3 toOppB = (vertices[b.oppVertex] - vEdge0).normalized();
        const Vec3 toOppA = (vertices[a.oppVertex] - vEdge0).normalized();
        const bool convexForA = nA.dot(toOppB) < -sinThresh;
        const bool convexForB = nB.dot(toOppA) < -sinThresh;

        if (!convexForA) {
            triangles[a.triIdx].activeEdges &= static_cast<uint8_t>(~(1u << a.localEdge));
        }
        if (!convexForB) {
            triangles[b.triIdx].activeEdges &= static_cast<uint8_t>(~(1u << b.localEdge));
        }
    }
}

} // namespace

Result<std::shared_ptr<TriangleMeshShape>> cookTriangleMesh(
    const MeshInput& input,
    const BvhCookParams& params) {
    if (input.vertices.empty() || input.indices.size() < 3 || (input.indices.size() % 3) != 0) {
        return Result<std::shared_ptr<TriangleMeshShape>>::Error(
            StatusCode::InvalidArgument, "Invalid triangle mesh input");
    }

    const uint32_t vertCount = static_cast<uint32_t>(input.vertices.size());
    const uint32_t triCount = static_cast<uint32_t>(input.indices.size() / 3);
    const bool hasMats = (input.triangleMaterialSlots.size() == triCount);
    const bool hasFlags = (input.triangleSurfaceFlags.size() == triCount);
    const bool hasUvs = (input.uvs.size() == input.vertices.size());

    std::vector<TriBuildInfo> buildTris;
    buildTris.reserve(triCount);
    Aabb3f meshBounds = Aabb3f::empty();

    for (uint32_t t = 0; t < triCount; ++t) {
        const uint32_t i0 = input.indices[t * 3 + 0];
        const uint32_t i1 = input.indices[t * 3 + 1];
        const uint32_t i2 = input.indices[t * 3 + 2];
        if (i0 >= vertCount || i1 >= vertCount || i2 >= vertCount) {
            return Result<std::shared_ptr<TriangleMeshShape>>::Error(
                StatusCode::InvalidArgument, "Triangle index out of bounds");
        }
        const Vec3& v0 = input.vertices[i0];
        const Vec3& v1 = input.vertices[i1];
        const Vec3& v2 = input.vertices[i2];
        Aabb3f tb = Aabb3f::empty();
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
    bvh2.reserve(triCount * 2);
    buildBvh2Recursive(bvh2, buildTris, 0, triCount, maxLeaf);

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
    collapseBvhRecursive<8, Bvh8Node>(bvh2, 0, bvh8);

    std::vector<Bvh4Node> bvh4;
    bvh4.reserve(bvh2.size() / 2 + 1);
    collapseBvhRecursive<4, Bvh4Node>(bvh2, 0, bvh4);

    std::vector<Vec2> uvs = hasUvs ? input.uvs : std::vector<Vec2>{};
    auto shape = std::make_shared<TriangleMeshShape>(
        input.vertices,
        std::move(orderedTris),
        std::move(uvs),
        std::move(bvh8),
        std::move(bvh4),
        meshBounds);
    shape->setFlags(params.shapeFlags);
    return Result<std::shared_ptr<TriangleMeshShape>>::Ok(std::move(shape));
}

} // namespace cyphys::cook
