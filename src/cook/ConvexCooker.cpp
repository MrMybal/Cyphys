#include "cyphys/cook/ConvexCooker.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

namespace cyphys::cook {

namespace {

struct TriFace {
    uint32_t v0 = 0;
    uint32_t v1 = 0;
    uint32_t v2 = 0;
    Vec3 normal = Vec3::unitY();
    float dist = 0.0f;
    bool alive = true;
};

bool makeFace(const std::vector<Vec3>& pts, uint32_t a, uint32_t b, uint32_t c, TriFace& out) noexcept {
    const Vec3 e1 = pts[b] - pts[a];
    const Vec3 e2 = pts[c] - pts[a];
    const Vec3 cr = e1.cross(e2);
    const float lenSq = cr.lengthSq();
    if (lenSq <= 1e-12f) {
        return false;
    }
    out.v0 = a;
    out.v1 = b;
    out.v2 = c;
    out.normal = cr * (1.0f / std::sqrt(lenSq));
    out.dist = out.normal.dot(pts[a]);
    out.alive = true;
    return true;
}

void computeExactMassProps(
    const std::vector<Vec3>& verts,
    const std::vector<TriFace>& faces,
    float& outVol,
    Vec3& outCom,
    InertiaTensor& outUnitInertia) noexcept {
    // Signed tetrahedron divergence theorem (exact for closed CCW polyhedra).
    double totalVol6 = 0.0;
    Vec3d weightedCom{0.0, 0.0, 0.0};

    // Covariance accumulator around origin (for exact inertia tensor)
    double cxx = 0.0, cyy = 0.0, czz = 0.0;
    double cxy = 0.0, cyz = 0.0, czx = 0.0;

    for (const auto& f : faces) {
        if (!f.alive) continue;
        const Vec3d p0(verts[f.v0]);
        const Vec3d p1(verts[f.v1]);
        const Vec3d p2(verts[f.v2]);
        const double det = p0.dot(p1.cross(p2)); // 6 * signed volume
        totalVol6 += det;
        weightedCom += (p0 + p1 + p2) * (det * 0.25);

        const auto covAxis = [&](int a, int b) -> double {
            const double x0 = p0[a], x1 = p1[a], x2 = p2[a];
            const double y0 = p0[b], y1 = p1[b], y2 = p2[b];
            return det * (
                2.0 * (x0 * y0 + x1 * y1 + x2 * y2)
                + (x0 * y1 + x1 * y0)
                + (x0 * y2 + x2 * y0)
                + (x1 * y2 + x2 * y1)
            ) / 120.0;
        };

        cxx += covAxis(0, 0);
        cyy += covAxis(1, 1);
        czz += covAxis(2, 2);
        cxy += covAxis(0, 1);
        cyz += covAxis(1, 2);
        czx += covAxis(2, 0);
    }

    const double vol = totalVol6 / 6.0;
    if (vol <= 1e-9) {
        outVol = 1e-4f;
        outCom = Vec3::zero();
        outUnitInertia = InertiaTensor::fromDiagonal({1e-4f, 1e-4f, 1e-4f});
        return;
    }

    const Vec3d com = weightedCom * (1.0 / totalVol6);

    // Shift covariance from origin to center of mass: C_com = C_origin - V * (com * com^T)
    cxx -= vol * com.x * com.x;
    cyy -= vol * com.y * com.y;
    czz -= vol * com.z * com.z;
    cxy -= vol * com.x * com.y;
    cyz -= vol * com.y * com.z;
    czx -= vol * com.z * com.x;

    // Inertia tensor from covariance: I = trace(C)*E - C
    const float ixx = math::max(static_cast<float>(cyy + czz), 1e-6f);
    const float iyy = math::max(static_cast<float>(cxx + czz), 1e-6f);
    const float izz = math::max(static_cast<float>(cxx + cyy), 1e-6f);
    const float ixy = static_cast<float>(-cxy);
    const float iyz = static_cast<float>(-cyz);
    const float izx = static_cast<float>(-czx);

    outVol = static_cast<float>(vol);
    outCom = com.toFloat();
    outUnitInertia = InertiaTensor{Mat3{
        {ixx, ixy, izx},
        {ixy, iyy, iyz},
        {izx, iyz, izz},
    }};
}

} // namespace

Result<std::shared_ptr<ConvexHullShape>> cookConvexHull(
    const std::vector<Vec3>& points,
    const ConvexCookParams& params) {
    if (points.size() < 4) {
        return Result<std::shared_ptr<ConvexHullShape>>::Error(
            StatusCode::InvalidArgument, "ConvexHull requires at least 4 points");
    }

    // 1. Deterministic spatial weld (sort lexicographically then filter near-duplicates).
    std::vector<Vec3> sorted = points;
    std::sort(sorted.begin(), sorted.end(), [](const Vec3& a, const Vec3& b) {
        if (a.x != b.x) return a.x < b.x;
        if (a.y != b.y) return a.y < b.y;
        return a.z < b.z;
    });

    const float weldSq = params.weldEpsilon * params.weldEpsilon;
    std::vector<Vec3> uniquePts;
    uniquePts.reserve(sorted.size());
    for (const Vec3& p : sorted) {
        if (!p.isFinite()) continue;
        bool dup = false;
        for (size_t i = uniquePts.size(); i > 0 && uniquePts.size() - i < 32; --i) {
            if ((uniquePts[i - 1] - p).lengthSq() <= weldSq) {
                dup = true;
                break;
            }
        }
        if (!dup) {
            uniquePts.push_back(p);
        }
    }

    if (uniquePts.size() < 4) {
        return Result<std::shared_ptr<ConvexHullShape>>::Error(
            StatusCode::InvalidArgument, "Degenerate point cloud (< 4 unique points)");
    }

    // 2. Find initial non-degenerate simplex (tetrahedron) deterministically.
    uint32_t minX = 0, maxX = 0, minY = 0, maxY = 0, minZ = 0, maxZ = 0;
    for (uint32_t i = 1; i < static_cast<uint32_t>(uniquePts.size()); ++i) {
        if (uniquePts[i].x < uniquePts[minX].x) minX = i;
        if (uniquePts[i].x > uniquePts[maxX].x) maxX = i;
        if (uniquePts[i].y < uniquePts[minY].y) minY = i;
        if (uniquePts[i].y > uniquePts[maxY].y) maxY = i;
        if (uniquePts[i].z < uniquePts[minZ].z) minZ = i;
        if (uniquePts[i].z > uniquePts[maxZ].z) maxZ = i;
    }

    const std::array<uint32_t, 6> ext = {minX, maxX, minY, maxY, minZ, maxZ};
    uint32_t i0 = 0, i1 = 1;
    float bestDistSq = -1.0f;
    for (int a = 0; a < 6; ++a) {
        for (int b = a + 1; b < 6; ++b) {
            const float dSq = (uniquePts[ext[a]] - uniquePts[ext[b]]).lengthSq();
            if (dSq > bestDistSq) {
                bestDistSq = dSq;
                i0 = ext[a];
                i1 = ext[b];
            }
        }
    }
    if (bestDistSq <= 1e-10f) {
        return Result<std::shared_ptr<ConvexHullShape>>::Error(
            StatusCode::InvalidArgument, "Collinear/collapsed point cloud");
    }

    // Farthest point from line (i0, i1)
    uint32_t i2 = 0;
    float bestLineDistSq = -1.0f;
    const Vec3 lineDir = (uniquePts[i1] - uniquePts[i0]).normalized();
    for (uint32_t i = 0; i < static_cast<uint32_t>(uniquePts.size()); ++i) {
        if (i == i0 || i == i1) continue;
        const Vec3 v = uniquePts[i] - uniquePts[i0];
        const Vec3 perp = v - lineDir * v.dot(lineDir);
        const float dSq = perp.lengthSq();
        if (dSq > bestLineDistSq) {
            bestLineDistSq = dSq;
            i2 = i;
        }
    }
    if (bestLineDistSq <= 1e-10f) {
        return Result<std::shared_ptr<ConvexHullShape>>::Error(
            StatusCode::InvalidArgument, "Collinear point cloud");
    }

    // Farthest point from plane (i0, i1, i2)
    const Vec3 triN = (uniquePts[i1] - uniquePts[i0]).cross(uniquePts[i2] - uniquePts[i0]).normalized();
    uint32_t i3 = 0;
    float bestPlaneDist = -1.0f;
    for (uint32_t i = 0; i < static_cast<uint32_t>(uniquePts.size()); ++i) {
        if (i == i0 || i == i1 || i == i2) continue;
        const float d = math::abs((uniquePts[i] - uniquePts[i0]).dot(triN));
        if (d > bestPlaneDist) {
            bestPlaneDist = d;
            i3 = i;
        }
    }
    if (bestPlaneDist <= 1e-6f) {
        return Result<std::shared_ptr<ConvexHullShape>>::Error(
            StatusCode::InvalidArgument, "Coplanar point cloud");
    }

    // Ensure consistent outward orientation for initial tetrahedron
    const Vec3 tetCenter = (uniquePts[i0] + uniquePts[i1] + uniquePts[i2] + uniquePts[i3]) * 0.25f;
    std::vector<TriFace> faces;
    faces.reserve(64);
    const std::array<std::array<uint32_t, 3>, 4> initTris = {{
        {i0, i1, i2},
        {i0, i2, i3},
        {i0, i3, i1},
        {i1, i3, i2},
    }};
    for (const auto& t : initTris) {
        TriFace f{};
        if (makeFace(uniquePts, t[0], t[1], t[2], f)) {
            if (f.normal.dot(tetCenter) - f.dist > 0.0f) {
                makeFace(uniquePts, t[0], t[2], t[1], f);
            }
            faces.push_back(f);
        }
    }

    // 3. Deterministic Incremental Quickhull expansion.
    std::vector<uint8_t> used(uniquePts.size(), 0);
    used[i0] = used[i1] = used[i2] = used[i3] = 1;
    uint32_t hullVertCount = 4;

    const float planeEps = math::max(params.planeEpsilon, 1e-5f);
    while (hullVertCount < params.maxVertices) {
        // Select the farthest outside vertex across all alive faces (deterministic tie-break by index).
        int32_t bestPoint = -1;
        float bestDist = planeEps;
        for (uint32_t p = 0; p < static_cast<uint32_t>(uniquePts.size()); ++p) {
            if (used[p]) continue;
            float maxFaceDist = -std::numeric_limits<float>::max();
            for (const auto& f : faces) {
                if (!f.alive) continue;
                const float d = f.normal.dot(uniquePts[p]) - f.dist;
                if (d > maxFaceDist) {
                    maxFaceDist = d;
                }
            }
            if (maxFaceDist > bestDist) {
                bestDist = maxFaceDist;
                bestPoint = static_cast<int32_t>(p);
            }
        }

        if (bestPoint < 0) {
            break; // All points are inside or on the hull!
        }

        const uint32_t apex = static_cast<uint32_t>(bestPoint);
        used[apex] = 1;
        ++hullVertCount;

        // Collect all faces visible from apex (strictly positive signed distance).
        std::vector<uint8_t> visible(faces.size(), 0);
        for (size_t fi = 0; fi < faces.size(); ++fi) {
            if (!faces[fi].alive) continue;
            if (faces[fi].normal.dot(uniquePts[apex]) - faces[fi].dist > 1e-6f) {
                visible[fi] = 1;
            }
        }

        // Horizon edges: directed edges (u -> v) appearing on a visible face whose reverse (v -> u) is NOT on a visible face.
        std::map<std::pair<uint32_t, uint32_t>, int> edgeCount;
        for (size_t fi = 0; fi < faces.size(); ++fi) {
            if (!visible[fi]) continue;
            const auto& f = faces[fi];
            const std::array<std::pair<uint32_t, uint32_t>, 3> edges = {{
                {f.v0, f.v1},
                {f.v1, f.v2},
                {f.v2, f.v0},
            }};
            for (const auto& e : edges) {
                edgeCount[e] += 1;
            }
            faces[fi].alive = false;
        }

        for (const auto& [edge, count] : edgeCount) {
            if (count == 1 && edgeCount.find({edge.second, edge.first}) == edgeCount.end()) {
                TriFace nf{};
                if (makeFace(uniquePts, edge.first, edge.second, apex, nf)) {
                    if (nf.normal.dot(tetCenter) - nf.dist > 0.0f) {
                        makeFace(uniquePts, edge.second, edge.first, apex, nf);
                    }
                    faces.push_back(nf);
                }
            }
        }
    }

    // 4. Compact only vertices referenced by alive faces.
    std::vector<int32_t> remap(uniquePts.size(), -1);
    std::vector<Vec3> compactVerts;
    std::vector<TriFace> aliveFaces;
    for (const auto& f : faces) {
        if (!f.alive) continue;
        TriFace cf = f;
        const uint32_t idx[3] = {f.v0, f.v1, f.v2};
        uint32_t mapped[3] = {};
        for (int k = 0; k < 3; ++k) {
            if (remap[idx[k]] < 0) {
                remap[idx[k]] = static_cast<int32_t>(compactVerts.size());
                compactVerts.push_back(uniquePts[idx[k]]);
            }
            mapped[k] = static_cast<uint32_t>(remap[idx[k]]);
        }
        cf.v0 = mapped[0];
        cf.v1 = mapped[1];
        cf.v2 = mapped[2];
        aliveFaces.push_back(cf);
    }

    if (aliveFaces.size() < 4 || compactVerts.size() < 4) {
        return Result<std::shared_ptr<ConvexHullShape>>::Error(
            StatusCode::InternalError, "Convex hull construction produced degenerate mesh");
    }

    float volume = 0.0f;
    Vec3 com = Vec3::zero();
    InertiaTensor unitInertia;
    computeExactMassProps(compactVerts, aliveFaces, volume, com, unitInertia);

    std::vector<ConvexFace> outFaces;
    std::vector<uint32_t> outIndices;
    outFaces.reserve(aliveFaces.size());
    outIndices.reserve(aliveFaces.size() * 3);

    for (const auto& f : aliveFaces) {
        ConvexFace cf{};
        cf.normal = f.normal;
        cf.distance = f.dist;
        cf.firstIndex = static_cast<uint32_t>(outIndices.size());
        cf.indexCount = 3;
        outIndices.push_back(f.v0);
        outIndices.push_back(f.v1);
        outIndices.push_back(f.v2);
        outFaces.push_back(cf);
    }

    auto hull = std::make_shared<ConvexHullShape>(
        std::move(compactVerts),
        std::move(outFaces),
        std::move(outIndices),
        volume,
        com,
        unitInertia);
    return Result<std::shared_ptr<ConvexHullShape>>::Ok(std::move(hull));
}

Result<std::shared_ptr<CompoundShape>> decomposeConvex(
    const std::vector<Vec3>& vertices,
    const std::vector<uint32_t>& triangleIndices,
    const ConvexDecompositionParams& params) {
    if (vertices.size() < 4 || triangleIndices.size() < 12 || (triangleIndices.size() % 3) != 0) {
        return Result<std::shared_ptr<CompoundShape>>::Error(
            StatusCode::InvalidArgument, "Invalid mesh for convex decomposition");
    }

    // Deterministic binary spatial partitioning of triangle centroids up to maxHulls leaves.
    struct TriCluster {
        std::vector<uint32_t> tris;
    };

    const uint32_t triCount = static_cast<uint32_t>(triangleIndices.size() / 3);
    std::vector<Vec3> centroids(triCount);
    for (uint32_t t = 0; t < triCount; ++t) {
        centroids[t] = (vertices[triangleIndices[t * 3]]
            + vertices[triangleIndices[t * 3 + 1]]
            + vertices[triangleIndices[t * 3 + 2]]) * (1.0f / 3.0f);
    }

    std::vector<TriCluster> clusters(1);
    clusters[0].tris.resize(triCount);
    for (uint32_t t = 0; t < triCount; ++t) {
        clusters[0].tris[t] = t;
    }

    const uint32_t targetHulls = (std::max)(1u, params.maxHulls);
    while (clusters.size() < targetHulls) {
        // Pick largest cluster with >= 8 triangles
        size_t bestIdx = clusters.size();
        size_t bestSize = 7;
        for (size_t i = 0; i < clusters.size(); ++i) {
            if (clusters[i].tris.size() > bestSize) {
                bestSize = clusters[i].tris.size();
                bestIdx = i;
            }
        }
        if (bestIdx == clusters.size()) {
            break;
        }

        auto& c = clusters[bestIdx];
        Aabb3f box = Aabb3f::empty();
        for (uint32_t t : c.tris) {
            box.expand(centroids[t]);
        }
        const Vec3 sz = box.size();
        int axis = 0;
        if (sz.y > sz.x && sz.y >= sz.z) axis = 1;
        else if (sz.z > sz.x && sz.z > sz.y) axis = 2;

        std::sort(c.tris.begin(), c.tris.end(), [&](uint32_t a, uint32_t b) {
            if (centroids[a][axis] != centroids[b][axis]) {
                return centroids[a][axis] < centroids[b][axis];
            }
            return a < b;
        });

        const size_t mid = c.tris.size() / 2;
        TriCluster right;
        right.tris.assign(c.tris.begin() + static_cast<ptrdiff_t>(mid), c.tris.end());
        c.tris.resize(mid);
        clusters.push_back(std::move(right));
    }

    std::vector<SubShape> subShapes;
    ConvexCookParams cookParams{};
    cookParams.maxVertices = params.maxVerticesPerHull;

    for (size_t i = 0; i < clusters.size(); ++i) {
        std::vector<Vec3> pts;
        pts.reserve(clusters[i].tris.size() * 3);
        for (uint32_t t : clusters[i].tris) {
            pts.push_back(vertices[triangleIndices[t * 3 + 0]]);
            pts.push_back(vertices[triangleIndices[t * 3 + 1]]);
            pts.push_back(vertices[triangleIndices[t * 3 + 2]]);
        }
        auto hullRes = cookConvexHull(pts, cookParams);
        if (hullRes.ok()) {
            SubShape sub{};
            sub.shape = hullRes.value;
            sub.localTransform = Transform::identity();
            sub.userTag = static_cast<uint32_t>(i);
            subShapes.push_back(std::move(sub));
        }
    }

    if (subShapes.empty()) {
        return Result<std::shared_ptr<CompoundShape>>::Error(
            StatusCode::InternalError, "Convex decomposition produced zero valid hulls");
    }

    return Result<std::shared_ptr<CompoundShape>>::Ok(
        std::make_shared<CompoundShape>(std::move(subShapes)));
}

} // namespace cyphys::cook
