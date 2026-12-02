#include <CyInsightLib/Macros.hpp>
#include "cyphys/cook/ConvexCooker.h"
#include "cyphys/core/Types.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <new>
#include <utility>
#include <vector>

namespace cyphys::cook {

namespace {

constexpr uint32_t kNone = 0xFFFFFFFFu;

using HullResult = Result<std::shared_ptr<ConvexHullShape>>;

/// Triangle of the hull under construction. All geometry is evaluated in double precision in a
/// local frame centred on the input bounding box (translation-invariant, cancellation-free).
struct HullFace {
    std::array<uint32_t, 3> v{};
    /// adj[e] = face sharing the directed edge (v[e] -> v[(e+1)%3]) in reverse.
    std::array<uint32_t, 3> adj{kNone, kNone, kNone};
    cyskalyr::DVec3 normal{0.0, 1.0, 0.0};
    double dist = 0.0; // dot(normal, p) - dist = 0 (local frame)
    bool alive = true;
};

struct HorizonEdge {
    uint32_t from = 0;
    uint32_t to = 0;
    uint32_t nbFace = 0;
    uint32_t nbEdge = 0;
};

/// Scale-relative tolerances derived from the point cloud extent.
struct HullTolerances {
    double scale = 1.0;       // largest bounding-box side
    double degenerate = 0.0;  // collinear / coplanar detection distance
    double outside = 0.0;     // a point must be farther than this above a face to extend the hull
    double visible = 0.0;     // BFS visibility threshold (round-off level)
    double minCross = 0.0;    // minimum |cross| (= 2 * area) of a valid hull triangle
    double merge = 0.0;       // max vertex distance to the seed plane when merging coplanar faces
};

[[nodiscard]] bool computePlane(
    const std::vector<cyskalyr::DVec3>& pts, uint32_t a, uint32_t b, uint32_t c, double minCross,
    cyskalyr::DVec3& outNormal, double& outDist) noexcept {
    const cyskalyr::DVec3 cr = cyskalyr::cross(pts[b] - pts[a], pts[c] - pts[a]);
    const double len = cyskalyr::sqrt(cyskalyr::lengthSquared(cr));
    if (!(len > minCross)) {
        return false;
    }
    outNormal = cr * (1.0 / len);
    outDist = cyskalyr::dot(outNormal, pts[a]);
    return true;
}

[[nodiscard]] double faceDistance(const HullFace& f, const cyskalyr::DVec3& p) noexcept {
    return cyskalyr::dot(f.normal, p) - f.dist;
}

/// Exact mass properties of a closed, outward-oriented triangle mesh (signed tetrahedra about the
/// local origin). Returns false for a degenerate (zero / negative) volume.
[[nodiscard]] bool computeExactMassProps(
    const std::vector<cyskalyr::DVec3>& localVerts,
    const std::vector<HullFace>& faces,
    const cyskalyr::DVec3& origin,
    const HullTolerances& tol,
    float& outVol,
    cyskalyr::Vec3& outCom,
    InertiaTensor& outUnitInertia) noexcept {
    double totalVol6 = 0.0;
    cyskalyr::DVec3 weightedCom{0.0, 0.0, 0.0};
    double cxx = 0.0, cyy = 0.0, czz = 0.0;
    double cxy = 0.0, cyz = 0.0, czx = 0.0;

    for (const auto& f : faces) {
        const cyskalyr::DVec3& p0 = localVerts[f.v[0]];
        const cyskalyr::DVec3& p1 = localVerts[f.v[1]];
        const cyskalyr::DVec3& p2 = localVerts[f.v[2]];
        const double det = cyskalyr::dot(p0, cyskalyr::cross(p1, p2)); // 6 * signed volume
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
    const double minVol = tol.scale * tol.scale * tol.scale * 1e-12;
    if (!(vol > minVol)) {
        return false;
    }

    const cyskalyr::DVec3 com = weightedCom * (1.0 / totalVol6);

    // Shift covariance from the local origin to the center of mass: C_com = C_origin - V * (com * com^T)
    cxx -= vol * com.x * com.x;
    cyy -= vol * com.y * com.y;
    czz -= vol * com.z * com.z;
    cxy -= vol * com.x * com.y;
    cyz -= vol * com.y * com.z;
    czx -= vol * com.z * com.x;

    // Inertia tensor from covariance: I = trace(C)*E - C. The floor is relative to the hull size
    // (only guards against round-off; a 5 cm cube keeps its exact 5.2e-8 diagonal).
    const double floorI = vol * tol.scale * tol.scale * 1e-9;
    const float ixx = static_cast<float>((std::max)(cyy + czz, floorI));
    const float iyy = static_cast<float>((std::max)(cxx + czz, floorI));
    const float izz = static_cast<float>((std::max)(cxx + cyy, floorI));
    const float ixy = static_cast<float>(-cxy);
    const float iyz = static_cast<float>(-cyz);
    const float izx = static_cast<float>(-czx);

    outVol = static_cast<float>(vol);
    outCom = cyskalyr::Vec3(origin + com);
    outUnitInertia = InertiaTensor{cyskalyr::Mat3{
        {ixx, ixy, izx},
        {ixy, iyy, iyz},
        {izx, iyz, izz},
    }};
    return true;
}

/// Every directed edge must be unique and have its reverse: the hull is a closed 2-manifold.
[[nodiscard]] bool isClosedTriangleMesh(const std::vector<HullFace>& faces) {
    std::vector<std::pair<uint32_t, uint32_t>> edges;
    edges.reserve(faces.size() * 3);
    for (const auto& f : faces) {
        for (int e = 0; e < 3; ++e) {
            edges.emplace_back(f.v[static_cast<size_t>(e)], f.v[static_cast<size_t>((e + 1) % 3)]);
        }
    }
    std::sort(edges.begin(), edges.end());
    for (size_t i = 0; i < edges.size(); ++i) {
        if (edges[i].first == edges[i].second) return false;
        if (i > 0 && edges[i] == edges[i - 1]) return false;
        if (!std::binary_search(edges.begin(), edges.end(), std::make_pair(edges[i].second, edges[i].first))) {
            return false;
        }
    }
    return !faces.empty();
}

[[nodiscard]] uint32_t lookupSorted(const std::vector<std::pair<uint32_t, uint32_t>>& sorted, uint32_t key) noexcept {
    const auto it = std::lower_bound(sorted.begin(), sorted.end(), std::make_pair(key, 0u));
    return (it != sorted.end() && it->first == key) ? it->second : kNone;
}

HullResult cookConvexHullImpl(const std::vector<cyskalyr::Vec3>& points, const ConvexCookParams& params) {
    if (points.size() < 4) {
        return HullResult::Error(StatusCode::InvalidArgument, "ConvexHull requires at least 4 points");
    }

    // 1. Deterministic dedup + spatial weld (sort lexicographically, drop exact duplicates, then
    //    filter near-duplicates). The weld radius never exceeds 0.1% of the cloud extent.
    std::vector<cyskalyr::Vec3> sorted;
    sorted.reserve(points.size());
    cyskalyr::Aabb inputBox = cyskalyr::Aabb::empty();
    for (const cyskalyr::Vec3& p : points) {
        if (!cyskalyr::isFinite(p)) continue;
        sorted.push_back(p);
        inputBox.expand(p);
    }
    if (sorted.size() < 4) {
        return HullResult::Error(StatusCode::InvalidArgument, "Degenerate point cloud (< 4 finite points)");
    }
    std::sort(sorted.begin(), sorted.end(), [](const cyskalyr::Vec3& a, const cyskalyr::Vec3& b) { // by y, then z, then x
        if (a.y != b.y) return a.y < b.y;
        if (a.z != b.z) return a.z < b.z;
        return a.x < b.x;
    });
    sorted.erase(std::unique(sorted.begin(), sorted.end(), [](const cyskalyr::Vec3& a, const cyskalyr::Vec3& b) {
        return a.x == b.x && a.y == b.y && a.z == b.z;
    }), sorted.end());

    const cyskalyr::Vec3 boxSize = inputBox.size();
    const double scale = static_cast<double>((std::max)({boxSize.x, boxSize.y, boxSize.z}));
    if (!(scale > 0.0) || !cyskalyr::isFinite(scale)) {
        return HullResult::Error(StatusCode::InvalidArgument, "Collapsed point cloud");
    }

    const float weldEps = (cyskalyr::min)((cyskalyr::max)(params.weldEpsilon, 0.0f), static_cast<float>(scale * 1e-3));
    const float weldSq = weldEps * weldEps;
    std::vector<cyskalyr::Vec3> uniquePts;
    uniquePts.reserve(sorted.size());
    for (const cyskalyr::Vec3& p : sorted) {
        bool dup = false;
        for (size_t i = uniquePts.size(); i > 0 && uniquePts.size() - i < 32; --i) {
            if (cyskalyr::lengthSquared(uniquePts[i - 1] - p) <= weldSq) {
                dup = true;
                break;
            }
        }
        if (!dup) {
            uniquePts.push_back(p);
        }
    }

    if (uniquePts.size() < 4) {
        return HullResult::Error(StatusCode::InvalidArgument, "Degenerate point cloud (< 4 unique points)");
    }

    // Local double-precision frame (bounding-box center) + scale-relative tolerances.
    const cyskalyr::DVec3 origin = cyskalyr::DVec3(inputBox.center());
    double maxAbs = 0.0;
    for (int k = 0; k < 3; ++k) {
        maxAbs = (std::max)(maxAbs, cyskalyr::abs(static_cast<double>(inputBox.lower[k])));
        maxAbs = (std::max)(maxAbs, cyskalyr::abs(static_cast<double>(inputBox.upper[k])));
    }
    // ~1 ulp of the largest input coordinate: planar input quantized to float deviates by this much.
    const double floatNoise = static_cast<double>(std::numeric_limits<float>::epsilon()) * maxAbs;

    HullTolerances tol{};
    tol.scale = scale;
    tol.degenerate = (std::max)(scale * 1e-6, floatNoise);
    tol.outside = (std::max)(
        (std::min)(static_cast<double>((cyskalyr::max)(params.planeEpsilon, 0.0f)), scale * 1e-3),
        (std::max)(scale * 1e-7, floatNoise));
    tol.visible = scale * 1e-10;
    tol.minCross = scale * scale * 1e-12;
    tol.merge = 4.0 * tol.outside;

    const uint32_t n = static_cast<uint32_t>(uniquePts.size());
    std::vector<cyskalyr::DVec3> P(n);
    for (uint32_t i = 0; i < n; ++i) {
        P[i] = cyskalyr::DVec3(uniquePts[i]) - origin;
    }

    // 2. Find initial non-degenerate simplex (tetrahedron) deterministically.
    uint32_t minX = 0, maxX = 0, minY = 0, maxY = 0, minZ = 0, maxZ = 0;
    for (uint32_t i = 1; i < n; ++i) {
        if (uniquePts[i].x < uniquePts[minX].x) minX = i;
        if (uniquePts[i].x > uniquePts[maxX].x) maxX = i;
        if (uniquePts[i].y < uniquePts[minY].y) minY = i;
        if (uniquePts[i].y > uniquePts[maxY].y) maxY = i;
        if (uniquePts[i].z < uniquePts[minZ].z) minZ = i;
        if (uniquePts[i].z > uniquePts[maxZ].z) maxZ = i;
    }

    const std::array<uint32_t, 6> ext = {minY, maxY, minZ, maxZ, minX, maxX};
    uint32_t i0 = 0, i1 = 1;
    double bestDistSq = -1.0;
    for (size_t a = 0; a < 6; ++a) {
        for (size_t b = a + 1; b < 6; ++b) {
            const double dSq = cyskalyr::lengthSquared(P[ext[a]] - P[ext[b]]);
            if (dSq > bestDistSq) {
                bestDistSq = dSq;
                i0 = ext[a];
                i1 = ext[b];
            }
        }
    }
    if (!(cyskalyr::sqrt(bestDistSq) > tol.degenerate)) {
        return HullResult::Error(StatusCode::InvalidArgument, "Collinear/collapsed point cloud");
    }

    uint32_t i2 = kNone;
    double bestLineDistSq = -1.0;
    const cyskalyr::DVec3 lineDir = cyskalyr::normalizeOr(P[i1] - P[i0], cyskalyr::DVec3::zero(), 1e-12);
    for (uint32_t i = 0; i < n; ++i) {
        if (i == i0 || i == i1) continue;
        const cyskalyr::DVec3 v = P[i] - P[i0];
        const cyskalyr::DVec3 perp = v - lineDir * cyskalyr::dot(v, lineDir);
        const double dSq = cyskalyr::lengthSquared(perp);
        if (dSq > bestLineDistSq) {
            bestLineDistSq = dSq;
            i2 = i;
        }
    }
    if (i2 == kNone || !(cyskalyr::sqrt(bestLineDistSq) > tol.degenerate)) {
        return HullResult::Error(StatusCode::InvalidArgument, "Collinear point cloud");
    }

    const cyskalyr::DVec3 triN = cyskalyr::normalizeOr(cyskalyr::cross(P[i1] - P[i0], P[i2] - P[i0]), cyskalyr::DVec3::zero(), 1e-12);
    uint32_t i3 = kNone;
    double bestPlaneDist = -1.0;
    for (uint32_t i = 0; i < n; ++i) {
        if (i == i0 || i == i1 || i == i2) continue;
        const double d = cyskalyr::abs(cyskalyr::dot(P[i] - P[i0], triN));
        if (d > bestPlaneDist) {
            bestPlaneDist = d;
            i3 = i;
        }
    }
    if (i3 == kNone || !(bestPlaneDist > tol.degenerate)) {
        return HullResult::Error(StatusCode::InvalidArgument, "Coplanar point cloud");
    }

    // Strictly interior reference point (tetrahedron centroid) used for orientation checks.
    const cyskalyr::DVec3 interior = (P[i0] + P[i1] + P[i2] + P[i3]) * 0.25;

    std::vector<HullFace> faces;
    faces.reserve(64);
    const std::array<std::array<uint32_t, 3>, 4> initTris = {{
        {i0, i1, i2},
        {i0, i2, i3},
        {i0, i3, i1},
        {i1, i3, i2},
    }};
    for (const auto& t : initTris) {
        HullFace f{};
        f.v = t;
        if (!computePlane(P, f.v[0], f.v[1], f.v[2], tol.minCross, f.normal, f.dist)) {
            return HullResult::Error(StatusCode::InvalidArgument, "Degenerate initial simplex");
        }
        if (faceDistance(f, interior) > 0.0) {
            std::swap(f.v[1], f.v[2]);
            f.normal = -f.normal;
            f.dist = -f.dist;
        }
        faces.push_back(f);
    }
    for (uint32_t fi = 0; fi < 4; ++fi) {
        for (uint32_t e = 0; e < 3; ++e) {
            const uint32_t a = faces[fi].v[e];
            const uint32_t b = faces[fi].v[(e + 1) % 3];
            for (uint32_t gi = 0; gi < 4 && faces[fi].adj[e] == kNone; ++gi) {
                if (gi == fi) continue;
                for (uint32_t k = 0; k < 3; ++k) {
                    if (faces[gi].v[k] == b && faces[gi].v[(k + 1) % 3] == a) {
                        faces[fi].adj[e] = gi;
                        break;
                    }
                }
            }
            if (faces[fi].adj[e] == kNone) {
                return HullResult::Error(StatusCode::InternalError, "Inconsistent initial simplex");
            }
        }
    }

    // 3. Incremental Quickhull with per-point conflict assignment (each outside point remembers the
    //    face it is farthest above). Selection order: globally farthest point, ties -> lowest index.
    std::vector<uint32_t> faceStamp(faces.size(), 0u);
    std::vector<uint32_t> pointFace(n, kNone);
    std::vector<double> pointDist(n, 0.0);
    std::vector<uint32_t> outside;
    outside.reserve(n);
    for (uint32_t p = 0; p < n; ++p) {
        if (p == i0 || p == i1 || p == i2 || p == i3) continue;
        double best = tol.outside;
        for (uint32_t fi = 0; fi < 4; ++fi) {
            const double d = faceDistance(faces[fi], P[p]);
            if (d > best) {
                best = d;
                pointFace[p] = fi;
            }
        }
        if (pointFace[p] != kNone) {
            pointDist[p] = best;
            outside.push_back(p);
        }
    }

    std::vector<uint32_t> visibleList;
    std::vector<HorizonEdge> horizon;
    std::vector<std::pair<uint32_t, uint32_t>> byStart;
    std::vector<std::pair<uint32_t, uint32_t>> byEnd;
    std::vector<HullFace> newFaces;
    uint32_t stamp = 0;
    uint32_t hullVertCount = 4;
    const uint32_t maxVertices = (std::max)(4u, params.maxVertices);

    while (hullVertCount < maxVertices && !outside.empty()) {
        uint32_t apex = kNone;
        double bestDist = -1.0;
        for (uint32_t p : outside) {
            if (pointDist[p] > bestDist || (pointDist[p] == bestDist && p < apex)) {
                bestDist = pointDist[p];
                apex = p;
            }
        }
        const uint32_t startFace = pointFace[apex];
        pointFace[apex] = kNone; // consumed: either becomes a hull vertex or is skipped
        ++stamp;

        // Visible region: connected BFS from the face the apex was assigned to.
        visibleList.clear();
        visibleList.push_back(startFace);
        faceStamp[startFace] = stamp;
        for (size_t qi = 0; qi < visibleList.size(); ++qi) {
            const HullFace& f = faces[visibleList[qi]];
            for (uint32_t e = 0; e < 3; ++e) {
                const uint32_t nb = f.adj[e];
                if (faceStamp[nb] == stamp) continue;
                if (faceDistance(faces[nb], P[apex]) > tol.visible) {
                    faceStamp[nb] = stamp;
                    visibleList.push_back(nb);
                }
            }
        }

        // Horizon: edges of visible faces whose neighbour is not visible.
        horizon.clear();
        for (uint32_t fi : visibleList) {
            const HullFace& f = faces[fi];
            for (uint32_t e = 0; e < 3; ++e) {
                const uint32_t nb = f.adj[e];
                if (faceStamp[nb] == stamp) continue;
                HorizonEdge h{};
                h.from = f.v[e];
                h.to = f.v[(e + 1) % 3];
                h.nbFace = nb;
                h.nbEdge = kNone;
                for (uint32_t k = 0; k < 3; ++k) {
                    if (faces[nb].v[k] == h.to && faces[nb].v[(k + 1) % 3] == h.from) {
                        h.nbEdge = k;
                        break;
                    }
                }
                horizon.push_back(h);
            }
        }

        // Validate: the horizon must be a single simple loop and every new face non-degenerate and
        // outward-facing. Otherwise the apex is skipped (it lies within bestDist of the hull) and the
        // current hull stays closed.
        bool ok = horizon.size() >= 3;
        byStart.clear();
        byEnd.clear();
        for (uint32_t h = 0; ok && h < static_cast<uint32_t>(horizon.size()); ++h) {
            if (horizon[h].nbEdge == kNone) ok = false;
            byStart.emplace_back(horizon[h].from, h);
            byEnd.emplace_back(horizon[h].to, h);
        }
        if (ok) {
            std::sort(byStart.begin(), byStart.end());
            std::sort(byEnd.begin(), byEnd.end());
            for (size_t i = 1; ok && i < byStart.size(); ++i) {
                if (byStart[i].first == byStart[i - 1].first || byEnd[i].first == byEnd[i - 1].first) ok = false;
            }
        }
        if (ok) {
            uint32_t cur = 0;
            size_t steps = 0;
            do {
                cur = lookupSorted(byStart, horizon[cur].to);
                ++steps;
            } while (cur != kNone && cur != 0 && steps <= horizon.size());
            ok = (cur == 0 && steps == horizon.size());
        }
        newFaces.clear();
        for (size_t h = 0; ok && h < horizon.size(); ++h) {
            HullFace nf{};
            nf.v = {horizon[h].from, horizon[h].to, apex};
            if (!computePlane(P, nf.v[0], nf.v[1], nf.v[2], tol.minCross, nf.normal, nf.dist)
                || !(faceDistance(nf, interior) < -tol.visible)) {
                ok = false;
                break;
            }
            newFaces.push_back(nf);
        }
        if (!ok) {
            outside.erase(std::remove(outside.begin(), outside.end(), apex), outside.end());
            continue;
        }

        // Commit: stitch new faces to the horizon neighbours and to each other.
        const uint32_t base = static_cast<uint32_t>(faces.size());
        const uint32_t hCount = static_cast<uint32_t>(horizon.size());
        for (uint32_t h = 0; h < hCount; ++h) {
            HullFace nf = newFaces[h];
            nf.adj[0] = horizon[h].nbFace;
            nf.adj[1] = base + lookupSorted(byStart, horizon[h].to);   // edge (to -> apex)
            nf.adj[2] = base + lookupSorted(byEnd, horizon[h].from);   // edge (apex -> from)
            faces[horizon[h].nbFace].adj[horizon[h].nbEdge] = base + h;
            faces.push_back(nf);
            faceStamp.push_back(0u);
        }
        for (uint32_t fi : visibleList) {
            faces[fi].alive = false;
        }

        // Reassign the conflict points of the deleted faces to the new faces.
        for (uint32_t p : outside) {
            const uint32_t pf = pointFace[p];
            if (pf == kNone || faceStamp[pf] != stamp) continue;
            double best = tol.outside;
            uint32_t bestFace = kNone;
            for (uint32_t h = 0; h < hCount; ++h) {
                const double d = faceDistance(faces[base + h], P[p]);
                if (d > best) {
                    best = d;
                    bestFace = base + h;
                }
            }
            pointFace[p] = bestFace;
            pointDist[p] = best;
        }
        outside.erase(std::remove_if(outside.begin(), outside.end(),
            [&](uint32_t p) { return pointFace[p] == kNone; }), outside.end());
        ++hullVertCount;
    }

    // 4. Compact alive faces / referenced vertices (first-use order) and verify closure.
    std::vector<uint32_t> vertRemap(n, kNone);
    std::vector<uint32_t> faceRemap(faces.size(), kNone);
    std::vector<cyskalyr::Vec3> compactVerts;
    std::vector<cyskalyr::DVec3> compactLocal;
    std::vector<HullFace> aliveFaces;
    for (uint32_t fi = 0; fi < static_cast<uint32_t>(faces.size()); ++fi) {
        if (faces[fi].alive) {
            faceRemap[fi] = static_cast<uint32_t>(aliveFaces.size());
            aliveFaces.push_back(faces[fi]);
        }
    }
    for (auto& f : aliveFaces) {
        for (size_t k = 0; k < 3; ++k) {
            const uint32_t src = f.v[k];
            if (vertRemap[src] == kNone) {
                vertRemap[src] = static_cast<uint32_t>(compactVerts.size());
                compactVerts.push_back(uniquePts[src]);
                compactLocal.push_back(P[src]);
            }
            f.v[k] = vertRemap[src];
            f.adj[k] = (f.adj[k] < faceRemap.size()) ? faceRemap[f.adj[k]] : kNone;
        }
    }

    if (aliveFaces.size() < 4 || compactVerts.size() < 4) {
        return HullResult::Error(StatusCode::InternalError, "Convex hull construction produced degenerate mesh");
    }
    if (!isClosedTriangleMesh(aliveFaces)) {
        return HullResult::Error(StatusCode::InternalError, "Convex hull is not closed");
    }

    float volume = 0.0f;
    cyskalyr::Vec3 com = cyskalyr::Vec3::zero();
    InertiaTensor unitInertia;
    if (!computeExactMassProps(compactLocal, aliveFaces, origin, tol, volume, com, unitInertia)) {
        return HullResult::Error(StatusCode::InvalidArgument, "Degenerate convex hull volume");
    }

    std::vector<ConvexFace> outFaces;
    std::vector<uint32_t> outIndices;
    const auto emitTriangle = [&](const HullFace& f) {
        ConvexFace cf{};
        cf.normal = cyskalyr::Vec3(f.normal);
        cf.distance = static_cast<float>(f.dist + cyskalyr::dot(f.normal, origin));
        cf.firstIndex = static_cast<uint32_t>(outIndices.size());
        cf.indexCount = 3;
        outIndices.push_back(f.v[0]);
        outIndices.push_back(f.v[1]);
        outIndices.push_back(f.v[2]);
        outFaces.push_back(cf);
    };

    if (params.mergeCoplanarFaces) {
        // Group connected coplanar triangles into convex polygons. Merge test is translation
        // invariant: normal angle vs the seed AND every vertex of the neighbour within tol.merge of
        // the seed plane. The merged polygon gets a refitted (area-weighted) plane.
        const uint32_t fCount = static_cast<uint32_t>(aliveFaces.size());
        std::vector<uint32_t> groupOf(fCount, kNone);
        std::vector<uint32_t> group;
        std::vector<std::pair<uint32_t, uint32_t>> boundary;
        std::vector<uint32_t> poly;
        std::vector<uint32_t> cleanPoly;
        const double cosThresh = static_cast<double>(params.coplanarNormalCos);

        for (uint32_t seed = 0; seed < fCount; ++seed) {
            if (groupOf[seed] != kNone) continue;
            groupOf[seed] = seed;
            group.assign(1, seed);
            const cyskalyr::DVec3 seedN = aliveFaces[seed].normal;
            const double seedD = aliveFaces[seed].dist;

            for (size_t qi = 0; qi < group.size(); ++qi) {
                const HullFace& cur = aliveFaces[group[qi]];
                for (size_t e = 0; e < 3; ++e) {
                    const uint32_t nb = cur.adj[e];
                    if (nb == kNone || groupOf[nb] != kNone) continue;
                    const HullFace& nf = aliveFaces[nb];
                    if (cyskalyr::dot(nf.normal, seedN) < cosThresh) continue;
                    bool onPlane = true;
                    for (size_t k = 0; k < 3 && onPlane; ++k) {
                        onPlane = cyskalyr::abs(cyskalyr::dot(seedN, compactLocal[nf.v[k]]) - seedD) <= tol.merge;
                    }
                    if (onPlane) {
                        groupOf[nb] = seed;
                        group.push_back(nb);
                    }
                }
            }

            if (group.size() == 1) {
                emitTriangle(aliveFaces[seed]);
                continue;
            }

            // Boundary directed edges (neighbour outside this group), walked into a single loop.
            boundary.clear();
            cyskalyr::DVec3 areaNormal{0.0, 0.0, 0.0};
            for (uint32_t fi : group) {
                const HullFace& f = aliveFaces[fi];
                areaNormal += cyskalyr::cross(compactLocal[f.v[1]] - compactLocal[f.v[0]], compactLocal[f.v[2]] - compactLocal[f.v[0]]);
                for (size_t e = 0; e < 3; ++e) {
                    if (f.adj[e] == kNone || groupOf[f.adj[e]] != seed) {
                        boundary.emplace_back(f.v[e], f.v[(e + 1) % 3]);
                    }
                }
            }
            std::sort(boundary.begin(), boundary.end());
            bool simple = boundary.size() >= 3;
            for (size_t i = 1; simple && i < boundary.size(); ++i) {
                if (boundary[i].first == boundary[i - 1].first) simple = false;
            }
            poly.clear();
            if (simple) {
                const uint32_t startV = boundary.front().first;
                uint32_t curV = startV;
                for (size_t guard = 0; guard <= boundary.size(); ++guard) {
                    poly.push_back(curV);
                    const uint32_t next = lookupSorted(boundary, curV);
                    if (next == kNone) { simple = false; break; }
                    if (next == startV) break;
                    curV = next;
                }
                simple = simple && poly.size() == boundary.size();
            }

            const cyskalyr::DVec3 fitN = cyskalyr::normalizeOr(areaNormal, seedN, 1e-12);
            if (simple && poly.size() >= 3 && cyskalyr::dot(fitN, seedN) > 0.0) {
                // Remove collinear intermediate vertices along polygon boundary
                cleanPoly.clear();
                for (size_t i = 0; i < poly.size(); ++i) {
                    const cyskalyr::Vec3& pPrev = compactVerts[poly[(i + poly.size() - 1) % poly.size()]];
                    const cyskalyr::Vec3& pCur = compactVerts[poly[i]];
                    const cyskalyr::Vec3& pNext = compactVerts[poly[(i + 1) % poly.size()]];
                    const cyskalyr::Vec3 e1 = cyskalyr::normalizeOr(pCur - pPrev, cyskalyr::Vec3::zero(), 1e-6f);
                    const cyskalyr::Vec3 e2 = cyskalyr::normalizeOr(pNext - pCur, cyskalyr::Vec3::zero(), 1e-6f);
                    if (cyskalyr::dot(e1, e2) < 0.9999f) {
                        cleanPoly.push_back(poly[i]);
                    }
                }
                if (cleanPoly.size() < 3) cleanPoly = poly;

                // Refit: area-weighted normal, supporting distance (all group vertices behind the plane).
                double fitD = -std::numeric_limits<double>::max();
                for (uint32_t fi : group) {
                    for (size_t k = 0; k < 3; ++k) {
                        fitD = (std::max)(fitD, cyskalyr::dot(fitN, compactLocal[aliveFaces[fi].v[k]]));
                    }
                }
                ConvexFace cf{};
                cf.normal = cyskalyr::Vec3(fitN);
                cf.distance = static_cast<float>(fitD + cyskalyr::dot(fitN, origin));
                cf.firstIndex = static_cast<uint32_t>(outIndices.size());
                cf.indexCount = static_cast<uint32_t>(cleanPoly.size());
                for (uint32_t vi : cleanPoly) outIndices.push_back(vi);
                outFaces.push_back(cf);
            } else {
                // Fallback to original triangles if boundary loop was non-simple
                for (uint32_t fi : group) {
                    emitTriangle(aliveFaces[fi]);
                }
            }
        }
    } else {
        outFaces.reserve(aliveFaces.size());
        outIndices.reserve(aliveFaces.size() * 3);
        for (const auto& f : aliveFaces) {
            emitTriangle(f);
        }
    }

    auto hull = std::make_shared<ConvexHullShape>(
        std::move(compactVerts),
        std::move(outFaces),
        std::move(outIndices),
        volume,
        com,
        unitInertia);
    return HullResult::Ok(std::move(hull));
}

using CompoundResult = Result<std::shared_ptr<CompoundShape>>;

CompoundResult decomposeConvexImpl(
    const std::vector<cyskalyr::Vec3>& vertices,
    const std::vector<uint32_t>& triangleIndices,
    const ConvexDecompositionParams& params) {
    if (vertices.size() < 4 || triangleIndices.size() < 12 || (triangleIndices.size() % 3) != 0) {
        return CompoundResult::Error(StatusCode::InvalidArgument, "Invalid mesh for convex decomposition");
    }
    if (triangleIndices.size() / 3 > static_cast<size_t>(std::numeric_limits<uint32_t>::max())) {
        return CompoundResult::Error(StatusCode::CapacityExceeded, "Too many triangles for convex decomposition");
    }
    for (uint32_t idx : triangleIndices) {
        if (idx >= vertices.size()) {
            return CompoundResult::Error(StatusCode::InvalidArgument, "Triangle index out of bounds in convex decomposition");
        }
        if (!cyskalyr::isFinite(vertices[idx])) {
            return CompoundResult::Error(StatusCode::InvalidArgument, "Non-finite vertex in convex decomposition");
        }
    }

    // Concavity-driven convex decomposition (V-HACD style): splits only clusters whose
    // measured concavity against their convex hull exceeds params.maxConcavity!
    struct TriCluster {
        std::vector<uint32_t> tris;
        float concavity = 0.0f;
        cyskalyr::Vec3 deepestPoint = cyskalyr::Vec3::zero();
        bool evaluated = false;
        bool hullCooked = false;
        std::shared_ptr<ConvexHullShape> hull; // cached between evaluation and final emission
    };

    const uint32_t triCount = static_cast<uint32_t>(triangleIndices.size() / 3);
    std::vector<cyskalyr::Vec3> centroids(triCount);
    for (uint32_t t = 0; t < triCount; ++t) {
        centroids[t] = (vertices[triangleIndices[t * 3]]
            + vertices[triangleIndices[t * 3 + 1]]
            + vertices[triangleIndices[t * 3 + 2]]) * (1.0f / 3.0f);
    }

    ConvexCookParams cookParams{};
    cookParams.maxVertices = params.maxVerticesPerHull;
    const float planarHalfThickness = (cyskalyr::max)(params.planarClusterHalfThickness, 0.0f);

    std::vector<cyskalyr::Vec3> pts;
    // Cooks (once) the hull of a cluster. Planar clusters (hull fails as coplanar) are extruded by
    // +-planarHalfThickness * diagonal along their area-weighted normal instead of being dropped.
    auto cookClusterHull = [&](TriCluster& c) {
        if (c.hullCooked) return;
        c.hullCooked = true;
        c.hull.reset();
        pts.clear();
        pts.reserve(c.tris.size() * 3);
        cyskalyr::Aabb box = cyskalyr::Aabb::empty();
        cyskalyr::DVec3 areaNormal{0.0, 0.0, 0.0};
        for (uint32_t t : c.tris) {
            const cyskalyr::Vec3& p0 = vertices[triangleIndices[t * 3 + 0]];
            const cyskalyr::Vec3& p1 = vertices[triangleIndices[t * 3 + 1]];
            const cyskalyr::Vec3& p2 = vertices[triangleIndices[t * 3 + 2]];
            pts.push_back(p0);
            pts.push_back(p1);
            pts.push_back(p2);
            box.expand(p0);
            box.expand(p1);
            box.expand(p2);
            areaNormal += cyskalyr::cross(cyskalyr::DVec3(p1) - cyskalyr::DVec3(p0), cyskalyr::DVec3(p2) - cyskalyr::DVec3(p0));
        }
        auto hullRes = cookConvexHullImpl(pts, cookParams);
        if (hullRes.ok()) {
            c.hull = std::move(hullRes.value);
            return;
        }
        const float diag = cyskalyr::length(box.size());
        const double areaLen = cyskalyr::sqrt(cyskalyr::lengthSquared(areaNormal));
        if (planarHalfThickness <= 0.0f || !(diag > 0.0f) || !(areaLen > 0.0)) {
            return; // zero-area (collinear) cluster: nothing to collide with
        }
        const cyskalyr::Vec3 nrm = cyskalyr::Vec3(areaNormal * (1.0 / areaLen));
        const cyskalyr::Vec3 offset = nrm * (diag * planarHalfThickness);
        const size_t baseCount = pts.size();
        for (size_t i = 0; i < baseCount; ++i) {
            const cyskalyr::Vec3 p = pts[i];
            pts[i] = p + offset;
            pts.push_back(p - offset);
        }
        auto thickRes = cookConvexHullImpl(pts, cookParams);
        if (thickRes.ok()) {
            c.hull = std::move(thickRes.value);
        }
    };

    auto evaluateConcavity = [&](TriCluster& c) {
        if (c.evaluated) return;
        c.evaluated = true;
        c.concavity = 0.0f;
        if (c.tris.size() < 4) return;

        cyskalyr::Aabb box = cyskalyr::Aabb::empty();
        for (uint32_t t : c.tris) {
            box.expand(vertices[triangleIndices[t * 3 + 0]]);
            box.expand(vertices[triangleIndices[t * 3 + 1]]);
            box.expand(vertices[triangleIndices[t * 3 + 2]]);
        }
        const float diag = (cyskalyr::max)(cyskalyr::length(box.size()), 1e-2f); // cm
        cookClusterHull(c);
        if (!c.hull) return;

        const auto& hull = *c.hull;
        // Measure concavity: for every triangle vertex & centroid, compute its minimum inward depth
        // to the convex hull boundary (0 if on hull surface; > 0 if inside a concave pocket!).
        float maxDepth = 0.0f;
        cyskalyr::Vec3 bestPt = box.center();
        auto checkPt = [&](const cyskalyr::Vec3& p) {
            float minDistToFace = std::numeric_limits<float>::max();
            for (const auto& f : hull.faces()) {
                const float d = f.distance - cyskalyr::dot(f.normal, p);
                if (d < minDistToFace) minDistToFace = d;
            }
            if (minDistToFace > maxDepth) {
                maxDepth = minDistToFace;
                bestPt = p;
            }
        };
        for (uint32_t t : c.tris) {
            checkPt(centroids[t]);
            checkPt(vertices[triangleIndices[t * 3 + 0]]);
            checkPt(vertices[triangleIndices[t * 3 + 1]]);
            checkPt(vertices[triangleIndices[t * 3 + 2]]);
        }
        c.concavity = maxDepth / diag;
        c.deepestPoint = bestPt;
    };

    std::vector<TriCluster> clusters(1);
    clusters[0].tris.resize(triCount);
    for (uint32_t t = 0; t < triCount; ++t) {
        clusters[0].tris[t] = t;
    }

    const uint32_t targetHulls = (std::max)(1u, params.maxHulls);
    while (clusters.size() < targetHulls) {
        size_t bestIdx = clusters.size();
        if (params.splitByConcavity) {
            float worstConcavity = params.maxConcavity;
            for (size_t i = 0; i < clusters.size(); ++i) {
                if (clusters[i].tris.size() < 8) continue;
                evaluateConcavity(clusters[i]);
                if (clusters[i].concavity > worstConcavity) {
                    worstConcavity = clusters[i].concavity;
                    bestIdx = i;
                }
            }
        } else {
            size_t bestSize = 7;
            for (size_t i = 0; i < clusters.size(); ++i) {
                if (clusters[i].tris.size() > bestSize) {
                    bestSize = clusters[i].tris.size();
                    bestIdx = i;
                }
            }
        }
        if (bestIdx == clusters.size()) {
            break;
        }

        auto& c = clusters[bestIdx];
        cyskalyr::Aabb box = cyskalyr::Aabb::empty();
        for (uint32_t t : c.tris) {
            box.expand(centroids[t]);
        }
        const cyskalyr::Vec3 sz = box.size();
        // Ties between axes prefer right (Y), then up (Z), then forward (X).
        int axis = 1;
        if (sz.z > sz.y && sz.z >= sz.x) axis = 2;
        else if (sz.x > sz.y && sz.x > sz.z) axis = 0;

        // Partition around the deepest concave pocket point if it yields a valid split, else median
        size_t mid = c.tris.size() / 2;
        if (params.splitByConcavity) {
            const float pivot = c.deepestPoint[axis];
            auto it = std::stable_partition(c.tris.begin(), c.tris.end(), [&](uint32_t t) {
                return centroids[t][axis] < pivot;
            });
            const size_t part = static_cast<size_t>(it - c.tris.begin());
            if (part >= 4 && c.tris.size() - part >= 4) {
                mid = part;
            } else {
                std::sort(c.tris.begin(), c.tris.end(), [&](uint32_t a, uint32_t b) {
                    if (centroids[a][axis] != centroids[b][axis]) return centroids[a][axis] < centroids[b][axis];
                    return a < b;
                });
            }
        } else {
            std::sort(c.tris.begin(), c.tris.end(), [&](uint32_t a, uint32_t b) {
                if (centroids[a][axis] != centroids[b][axis]) return centroids[a][axis] < centroids[b][axis];
                return a < b;
            });
        }

        TriCluster right;
        right.tris.assign(c.tris.begin() + static_cast<ptrdiff_t>(mid), c.tris.end());
        c.tris.resize(mid);
        c.evaluated = false;
        c.hullCooked = false;
        c.hull.reset();
        clusters.push_back(std::move(right));
    }

    std::vector<SubShape> subShapes;
    subShapes.reserve(clusters.size());
    for (size_t i = 0; i < clusters.size(); ++i) {
        cookClusterHull(clusters[i]);
        if (clusters[i].hull) {
            SubShape sub{};
            sub.shape = clusters[i].hull;
            sub.localTransform = cyskalyr::RigidTransform::identity();
            sub.userTag = static_cast<uint32_t>(i);
            subShapes.push_back(std::move(sub));
        }
    }

    if (subShapes.empty()) {
        return CompoundResult::Error(StatusCode::InvalidArgument, "Convex decomposition produced zero valid hulls");
    }

    return CompoundResult::Ok(std::make_shared<CompoundShape>(std::move(subShapes)));
}

} // namespace

Result<std::shared_ptr<ConvexHullShape>> cookConvexHull(
    const std::vector<cyskalyr::Vec3>& points,
    const ConvexCookParams& params) {
    CYI_SCOPE("Cyphys/Cook/convexHull");
    try {
        return cookConvexHullImpl(points, params);
    } catch (const std::bad_alloc&) {
        return HullResult::Error(StatusCode::OutOfMemory, "Out of memory");
    }
}

Result<std::shared_ptr<CompoundShape>> decomposeConvex(
    const std::vector<cyskalyr::Vec3>& vertices,
    const std::vector<uint32_t>& triangleIndices,
    const ConvexDecompositionParams& params) {
    CYI_SCOPE("Cyphys/Cook/decompose");
    try {
        return decomposeConvexImpl(vertices, triangleIndices, params);
    } catch (const std::bad_alloc&) {
        return CompoundResult::Error(StatusCode::OutOfMemory, "Out of memory");
    }
}

} // namespace cyphys::cook
