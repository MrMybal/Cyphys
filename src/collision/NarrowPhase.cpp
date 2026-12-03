#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/ConvexHullShape.h"
#include "cyphys/collision/Gjk.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/TriangleMeshShape.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>
#include "collision/CompoundFrames.h"

namespace cyphys {

void ContactManifold::addPoint(const ContactPoint& pt) noexcept {
    // Check if very close to an existing contact point; if so keep deeper one.
    for (uint8_t i = 0; i < pointCount; ++i) {
        if (cyskalyr::lengthSquared(points[i].worldPointA - pt.worldPointA) < 1e-1f) { // cm^2 (3.2 mm)
            if (pt.separation < points[i].separation) {
                points[i] = pt;
            }
            return;
        }
    }

    if (pointCount < kMaxPoints) {
        points[pointCount++] = pt;
        return;
    }

    // 4-point reduction maximizing manifold spread while always preserving deepest point.
    ContactPoint cand[5] = {points[0], points[1], points[2], points[3], pt};
    int deepest = 0;
    for (int i = 1; i < 5; ++i) {
        if (cand[i].separation < cand[deepest].separation) {
            deepest = i;
        }
    }

    auto quadArea = [&](int a, int b, int c, int d) noexcept -> float {
        const cyskalyr::Vec3 ab = cand[b].worldPointA - cand[a].worldPointA;
        const cyskalyr::Vec3 ac = cand[c].worldPointA - cand[a].worldPointA;
        const cyskalyr::Vec3 ad = cand[d].worldPointA - cand[a].worldPointA;
        return cyskalyr::lengthSquared(cyskalyr::cross(ab, ac)) + cyskalyr::lengthSquared(cyskalyr::cross(ac, ad));
    };

    float bestArea = -1.0f;
    int dropIdx = 4;
    for (int drop = 0; drop < 5; ++drop) {
        if (drop == deepest) continue;
        int idx[4];
        int k = 0;
        for (int i = 0; i < 5; ++i) {
            if (i != drop) idx[k++] = i;
        }
        const float area = quadArea(idx[0], idx[1], idx[2], idx[3]);
        if (area > bestArea) {
            bestArea = area;
            dropIdx = drop;
        }
    }

    uint8_t out = 0;
    for (int i = 0; i < 5; ++i) {
        if (i != dropIdx) {
            points[out++] = cand[i];
        }
    }
    pointCount = 4;
}

// ============================================================================
// GJK / EPA (public in cyphys/collision/Gjk.h, shared with SceneQueries)
// ============================================================================

GjkConvex GjkConvex::fromShapeCore(const Shape& s, const cyskalyr::RigidTransform& tf) noexcept {
    GjkConvex c{};
    c.shape = &s;
    c.transform = tf;
    if (s.type() == ShapeType::Sphere) {
        c.kind = Kind::Core;
        c.core[0] = tf.translation;
        c.coreCount = 1;
        c.radius = static_cast<const SphereShape&>(s).radius();
    } else if (s.type() == ShapeType::Capsule) {
        const auto& cap = static_cast<const CapsuleShape&>(s);
        c.kind = Kind::Core;
        c.core[0] = cyskalyr::transformPoint(tf, {0.0f, 0.0f, -cap.halfHeight()});
        c.core[1] = cyskalyr::transformPoint(tf, {0.0f, 0.0f, cap.halfHeight()});
        c.coreCount = 2;
        c.radius = cap.radius();
    } else {
        c.kind = Kind::Shape;
    }
    return c;
}

GjkConvex GjkConvex::fromShapeFull(const Shape& s, const cyskalyr::RigidTransform& tf) noexcept {
    GjkConvex c{};
    c.kind = Kind::Shape;
    c.shape = &s;
    c.transform = tf;
    return c;
}

GjkConvex GjkConvex::fromPoints(const cyskalyr::Vec3* pts, uint32_t count) noexcept {
    GjkConvex c{};
    c.kind = Kind::Points;
    c.points = pts;
    c.pointCount = count;
    return c;
}

cyskalyr::Vec3 GjkConvex::support(const cyskalyr::Vec3& dir) const noexcept {
    switch (kind) {
    case Kind::Shape:
        return cyskalyr::transformPoint(transform, shape->support(cyskalyr::inverseTransformDirection(transform, dir)));
    case Kind::Points: {
        uint32_t best = 0;
        float bestDot = cyskalyr::dot(points[0], dir);
        for (uint32_t i = 1; i < pointCount; ++i) {
            const float d = cyskalyr::dot(points[i], dir);
            if (d > bestDot) {
                bestDot = d;
                best = i;
            }
        }
        return points[best];
    }
    case Kind::Core:
    default:
        if (coreCount == 2 && cyskalyr::dot(core[1], dir) > cyskalyr::dot(core[0], dir)) {
            return core[1];
        }
        return core[0];
    }
}

cyskalyr::Vec3 GjkConvex::center() const noexcept {
    switch (kind) {
    case Kind::Shape:
        return cyskalyr::transformPoint(transform, shape->localBounds().center());
    case Kind::Points: {
        cyskalyr::Vec3 c = cyskalyr::Vec3::zero();
        for (uint32_t i = 0; i < pointCount; ++i) {
            c += points[i];
        }
        return (pointCount > 0) ? c * (1.0f / static_cast<float>(pointCount)) : c;
    }
    case Kind::Core:
    default:
        return (coreCount == 2) ? (core[0] + core[1]) * 0.5f : core[0];
    }
}

namespace {

constexpr int kGjkMaxIterations = 64;
constexpr float kGjkRelTolerance = 2e-6f;
constexpr float kGjkTouchDistSq = 1e-6f; // cm^2: cores closer than 1e-3 cm (10 um) are treated as intersecting (EPA)

struct GjkWorkSimplex {
    GjkSimplexVertex v[4];
    float w[4] = {1.0f, 0.0f, 0.0f, 0.0f};
    int n = 0;
};

inline GjkSimplexVertex minkowskiSupport(const GjkConvex& a, const GjkConvex& b, const cyskalyr::Vec3& d) noexcept {
    GjkSimplexVertex r;
    r.pA = a.support(d);
    r.pB = b.support(-d);
    r.p = r.pA - r.pB;
    return r;
}

inline cyskalyr::Vec3 simplexPoint(const GjkWorkSimplex& s) noexcept {
    cyskalyr::Vec3 p = cyskalyr::Vec3::zero();
    for (int i = 0; i < s.n; ++i) {
        p += s.v[i].p * s.w[i];
    }
    return p;
}

inline void keepVertex(GjkWorkSimplex& s, int i) noexcept {
    s.v[0] = s.v[i];
    s.w[0] = 1.0f;
    s.n = 1;
}

inline void keepEdge(GjkWorkSimplex& s, int i, int j, float t) noexcept {
    const GjkSimplexVertex a = s.v[i];
    const GjkSimplexVertex b = s.v[j];
    s.v[0] = a;
    s.v[1] = b;
    s.w[0] = 1.0f - t;
    s.w[1] = t;
    s.n = 2;
}

void solveSegment(GjkWorkSimplex& s) noexcept {
    const cyskalyr::Vec3 a = s.v[0].p;
    const cyskalyr::Vec3 ab = s.v[1].p - a;
    const float den = cyskalyr::dot(ab, ab);
    if (den <= kLengthSqEpsilon) {
        keepVertex(s, 0);
        return;
    }
    const float t = -cyskalyr::dot(a, ab) / den;
    if (t <= 0.0f) {
        keepVertex(s, 0);
    } else if (t >= 1.0f) {
        keepVertex(s, 1);
    } else {
        keepEdge(s, 0, 1, t);
    }
}

void solveTriangle(GjkWorkSimplex& s) noexcept {
    // Ericson, Real-Time Collision Detection 5.1.5 (closest point on triangle to the origin).
    const cyskalyr::Vec3 a = s.v[0].p;
    const cyskalyr::Vec3 b = s.v[1].p;
    const cyskalyr::Vec3 c = s.v[2].p;
    const cyskalyr::Vec3 ab = b - a;
    const cyskalyr::Vec3 ac = c - a;
    const cyskalyr::Vec3 ap = -a;
    const float d1 = cyskalyr::dot(ab, ap);
    const float d2 = cyskalyr::dot(ac, ap);
    if (d1 <= 0.0f && d2 <= 0.0f) {
        keepVertex(s, 0);
        return;
    }
    const cyskalyr::Vec3 bp = -b;
    const float d3 = cyskalyr::dot(ab, bp);
    const float d4 = cyskalyr::dot(ac, bp);
    if (d3 >= 0.0f && d4 <= d3) {
        keepVertex(s, 1);
        return;
    }
    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        const float den = d1 - d3;
        keepEdge(s, 0, 1, (den > 0.0f) ? d1 / den : 0.0f);
        return;
    }
    const cyskalyr::Vec3 cp = -c;
    const float d5 = cyskalyr::dot(ab, cp);
    const float d6 = cyskalyr::dot(ac, cp);
    if (d6 >= 0.0f && d5 <= d6) {
        keepVertex(s, 2);
        return;
    }
    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        const float den = d2 - d6;
        keepEdge(s, 0, 2, (den > 0.0f) ? d2 / den : 0.0f);
        return;
    }
    const float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
        const float den = (d4 - d3) + (d5 - d6);
        keepEdge(s, 1, 2, (den > 0.0f) ? (d4 - d3) / den : 0.0f);
        return;
    }
    const float sum = va + vb + vc;
    if (!(sum > 1e-4f)) { // cm^4
        // Degenerate (collinear) triangle: best of the three edges.
        GjkWorkSimplex best{};
        float bestD2 = std::numeric_limits<float>::max();
        const int edges[3][2] = {{0, 1}, {1, 2}, {0, 2}};
        for (const auto& e : edges) {
            GjkWorkSimplex t{};
            t.v[0] = s.v[e[0]];
            t.v[1] = s.v[e[1]];
            t.n = 2;
            solveSegment(t);
            const float d2e = cyskalyr::lengthSquared(simplexPoint(t));
            if (d2e < bestD2) {
                bestD2 = d2e;
                best = t;
            }
        }
        s = best;
        return;
    }
    const float inv = 1.0f / sum;
    const float v = vb * inv;
    const float w = vc * inv;
    s.w[0] = 1.0f - v - w;
    s.w[1] = v;
    s.w[2] = w;
    s.n = 3;
}

// Returns true when the origin lies inside (or on the boundary of) the tetrahedron.
bool solveTetrahedron(GjkWorkSimplex& s) noexcept {
    static constexpr int kFaces[4][4] = {{0, 1, 2, 3}, {0, 3, 1, 2}, {0, 2, 3, 1}, {1, 3, 2, 0}};
    bool anyOutside = false;
    GjkWorkSimplex best{};
    float bestD2 = std::numeric_limits<float>::max();
    for (const auto& f : kFaces) {
        const cyskalyr::Vec3 a = s.v[f[0]].p;
        const cyskalyr::Vec3 b = s.v[f[1]].p;
        const cyskalyr::Vec3 c = s.v[f[2]].p;
        const cyskalyr::Vec3 d = s.v[f[3]].p;
        const cyskalyr::Vec3 n = cyskalyr::cross(b - a, c - a);
        const float sO = -cyskalyr::dot(n, a);
        const float sD = cyskalyr::dot(n, d - a);
        const bool degenerate = (sD * sD) <= 1e-12f * cyskalyr::lengthSquared(n) * cyskalyr::lengthSquared(d - a);
        if (degenerate || sO * sD < 0.0f) {
            GjkWorkSimplex t{};
            t.v[0] = s.v[f[0]];
            t.v[1] = s.v[f[1]];
            t.v[2] = s.v[f[2]];
            t.n = 3;
            solveTriangle(t);
            const float d2 = cyskalyr::lengthSquared(simplexPoint(t));
            if (!anyOutside || d2 < bestD2) {
                bestD2 = d2;
                best = t;
            }
            anyOutside = true;
        }
    }
    if (!anyOutside) {
        s.w[0] = s.w[1] = s.w[2] = s.w[3] = 0.25f;
        return true;
    }
    s = best;
    return false;
}

} // namespace

GjkResult gjkDistance(const GjkConvex& a, const GjkConvex& b, float maxDistance) noexcept {
    GjkResult r{};
    GjkWorkSimplex s{};
    cyskalyr::Vec3 d0 = b.center() - a.center();
    if (cyskalyr::lengthSquared(d0) <= kLengthSqEpsilon) {
        d0 = cyskalyr::Vec3::unitY();
    }
    s.v[0] = minkowskiSupport(a, b, d0);
    s.w[0] = 1.0f;
    s.n = 1;
    cyskalyr::Vec3 v = s.v[0].p;
    float vv = cyskalyr::dot(v, v);
    bool intersect = false;
    const float maxDistSq = (maxDistance >= 0.0f) ? maxDistance * maxDistance : -1.0f;

    for (int iter = 0; iter < kGjkMaxIterations; ++iter) {
        r.iterations = static_cast<uint32_t>(iter + 1);
        if (vv <= kGjkTouchDistSq) {
            intersect = true;
            break;
        }
        const GjkSimplexVertex w = minkowskiSupport(a, b, -v);
        const float vw = cyskalyr::dot(v, w.p);
        // Lower bound on the distance is vw / |v|: early out when it already exceeds maxDistance.
        if (maxDistSq >= 0.0f && vw > 0.0f && vw * vw > vv * maxDistSq) {
            r.beyondMaxDistance = true;
            break;
        }
        if (vv - vw <= kGjkRelTolerance * vv) {
            break; // converged: ||v||^2 - v.w <= eps ||v||^2
        }
        bool duplicate = false;
        const float dupEps = 1e-12f * (cyskalyr::max)(1e4f, cyskalyr::lengthSquared(w.p)); // 1e4 cm^2 = 1 m^2
        for (int i = 0; i < s.n; ++i) {
            if (cyskalyr::lengthSquared(s.v[i].p - w.p) <= dupEps) {
                duplicate = true;
                break;
            }
        }
        if (duplicate) {
            break;
        }

        const GjkWorkSimplex prev = s;
        const float prevVV = vv;
        s.v[s.n] = w;
        s.w[s.n] = 0.0f;
        ++s.n;
        if (s.n == 2) {
            solveSegment(s);
        } else if (s.n == 3) {
            solveTriangle(s);
        } else if (solveTetrahedron(s)) {
            intersect = true;
            break;
        }
        v = simplexPoint(s);
        vv = cyskalyr::dot(v, v);
        if (!(vv < prevVV)) {
            // No progress (numerical floor): keep the previous, better simplex.
            s = prev;
            v = simplexPoint(s);
            vv = prevVV;
            break;
        }
    }

    r.simplexCount = s.n;
    for (int i = 0; i < s.n; ++i) {
        r.simplex[i] = s.v[i];
    }
    if (intersect) {
        r.intersecting = true;
        r.coreDistance = 0.0f;
        cyskalyr::Vec3 pa = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 pb = cyskalyr::Vec3::zero();
        float wsum = 0.0f;
        for (int i = 0; i < s.n; ++i) {
            pa += s.v[i].pA * s.w[i];
            pb += s.v[i].pB * s.w[i];
            wsum += s.w[i];
        }
        if (wsum > 1e-12f) {
            pa = pa * (1.0f / wsum);
            pb = pb * (1.0f / wsum);
        }
        r.coreA = pa;
        r.coreB = pb;
        return r;
    }

    const float dist = cyskalyr::sqrt(vv);
    r.coreDistance = dist;
    r.normal = (dist > 0.0f) ? (-v) * (1.0f / dist) : cyskalyr::Vec3::unitZ();
    cyskalyr::Vec3 pa = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 pb = cyskalyr::Vec3::zero();
    for (int i = 0; i < s.n; ++i) {
        pa += s.v[i].pA * s.w[i];
        pb += s.v[i].pB * s.w[i];
    }
    r.coreA = pa;
    r.coreB = pb;
    return r;
}

bool epaPenetration(const GjkConvex& a, const GjkConvex& b, const GjkResult& gjk, EpaResult& out) noexcept {
    constexpr int kMaxVerts = 64;
    constexpr int kMaxFaces = 128;
    constexpr int kMaxEdges = 96;
    constexpr int kMaxIterations = 64;

    struct Face {
        uint8_t a = 0;
        uint8_t b = 0;
        uint8_t c = 0;
        bool alive = false;
        cyskalyr::Vec3 n = cyskalyr::Vec3::unitZ();
        float d = 0.0f;
    };

    GjkSimplexVertex verts[kMaxVerts];
    int nv = 0;
    for (int i = 0; i < gjk.simplexCount && i < 4; ++i) {
        verts[nv++] = gjk.simplex[i];
    }
    if (nv == 0) {
        verts[nv++] = minkowskiSupport(a, b, cyskalyr::Vec3::unitY());
    }

    // Size estimate for relative tolerances.
    float scale = 0.0f;
    for (int i = 0; i < nv; ++i) {
        scale = (cyskalyr::max)(scale, cyskalyr::length(verts[i].p));
    }
    {
        const cyskalyr::Vec3 ext = minkowskiSupport(a, b, cyskalyr::Vec3::unitY()).p - minkowskiSupport(a, b, -cyskalyr::Vec3::unitY()).p;
        scale = (cyskalyr::max)(scale, cyskalyr::length(ext));
    }
    scale = (cyskalyr::max)(scale, 1e-1f); // cm
    const float lenEps = 1e-5f * scale;
    const float lenEpsSq = lenEps * lenEps;

    // --- Blow the simplex up into an affinely independent tetrahedron (never a flat one).
    static const cyskalyr::Vec3 kAxes[6] = {
        {1.0f, 0.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f},
        {0.0f, -1.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, {0.0f, 0.0f, -1.0f},
    };
    for (int pass = 0; pass < 12; ++pass) {
        if (nv == 1) {
            bool added = false;
            for (const cyskalyr::Vec3& ax : kAxes) {
                const GjkSimplexVertex sv = minkowskiSupport(a, b, ax);
                if (cyskalyr::lengthSquared(sv.p - verts[0].p) > lenEpsSq) {
                    verts[nv++] = sv;
                    added = true;
                    break;
                }
            }
            if (!added) return false;
        } else if (nv == 2) {
            const cyskalyr::Vec3 d = verts[1].p - verts[0].p;
            const float dLenSq = cyskalyr::lengthSquared(d);
            if (dLenSq <= lenEpsSq) {
                nv = 1;
                continue;
            }
            const cyskalyr::Vec3 dn = d * (1.0f / cyskalyr::sqrt(dLenSq));
            const cyskalyr::Vec3 ad{cyskalyr::abs(dn.x), cyskalyr::abs(dn.y), cyskalyr::abs(dn.z)};
            const cyskalyr::Vec3 axis = (ad.y <= ad.z && ad.y <= ad.x) ? cyskalyr::Vec3::unitY() : ((ad.z <= ad.x) ? cyskalyr::Vec3::unitZ() : cyskalyr::Vec3::unitX());
            const cyskalyr::Vec3 e1 = cyskalyr::normalizeOr(cyskalyr::cross(dn, axis), cyskalyr::Vec3::unitZ(), 1e-6f);
            const cyskalyr::Vec3 e2 = cyskalyr::normalizeOr(cyskalyr::cross(dn, e1), cyskalyr::Vec3::unitX(), 1e-6f);
            const cyskalyr::Vec3 e12 = cyskalyr::normalizeOr(e1 + e2, e1, 1e-6f);
            const cyskalyr::Vec3 dirs[6] = {e1, -e1, e2, -e2, e12, -e12};
            bool added = false;
            for (const cyskalyr::Vec3& dir : dirs) {
                const GjkSimplexVertex sv = minkowskiSupport(a, b, dir);
                const cyskalyr::Vec3 rel = sv.p - verts[0].p;
                const float lineDistSq = cyskalyr::lengthSquared(cyskalyr::cross(rel, dn));
                if (lineDistSq > lenEpsSq) {
                    verts[nv++] = sv;
                    added = true;
                    break;
                }
            }
            if (!added) return false;
        } else if (nv == 3) {
            const cyskalyr::Vec3 n = cyskalyr::cross(verts[1].p - verts[0].p, verts[2].p - verts[0].p);
            const float nLen = cyskalyr::length(n);
            if (nLen <= lenEps * scale) {
                nv = 2; // collinear: rebuild from the segment
                continue;
            }
            const cyskalyr::Vec3 nn = n * (1.0f / nLen);
            bool added = false;
            for (int sgn = 0; sgn < 2 && !added; ++sgn) {
                const cyskalyr::Vec3 dir = (sgn == 0) ? nn : -nn;
                const GjkSimplexVertex sv = minkowskiSupport(a, b, dir);
                const float h = cyskalyr::dot(sv.p - verts[0].p, nn);
                if (cyskalyr::abs(h) > lenEps) {
                    verts[nv++] = sv;
                    added = true;
                }
            }
            if (!added) return false;
        } else {
            const cyskalyr::Vec3 n = cyskalyr::cross(verts[1].p - verts[0].p, verts[2].p - verts[0].p);
            const float nLen = cyskalyr::length(n);
            const float h = (nLen > 0.0f) ? cyskalyr::abs(cyskalyr::dot(verts[3].p - verts[0].p, n)) / nLen : 0.0f;
            if (nLen <= lenEps * scale || h <= lenEps) {
                nv = 3; // flat tetrahedron: drop the last vertex and search along the normal
                continue;
            }
            break;
        }
    }
    if (nv != 4) {
        return false;
    }

    const cyskalyr::Vec3 centroid = (verts[0].p + verts[1].p + verts[2].p + verts[3].p) * 0.25f;

    Face faces[kMaxFaces];
    int nf = 0;
    auto buildFace = [&](int i, int j, int k, Face& f) noexcept -> bool {
        const cyskalyr::Vec3 n = cyskalyr::cross(verts[j].p - verts[i].p, verts[k].p - verts[i].p);
        const float lenSq = cyskalyr::lengthSquared(n);
        if (lenSq <= 1e-16f) { // cm^4 ((1 um)^4)
            return false;
        }
        f.a = static_cast<uint8_t>(i);
        f.b = static_cast<uint8_t>(j);
        f.c = static_cast<uint8_t>(k);
        f.n = n * (1.0f / cyskalyr::sqrt(lenSq));
        f.d = cyskalyr::dot(f.n, verts[i].p);
        f.alive = true;
        return true;
    };

    static constexpr int kInit[4][3] = {{0, 1, 2}, {0, 3, 1}, {0, 2, 3}, {1, 3, 2}};
    for (const auto& t : kInit) {
        Face f{};
        if (!buildFace(t[0], t[1], t[2], f)) {
            return false;
        }
        // Orient with the interior centroid, NOT the origin (the origin may lie on the boundary).
        if (cyskalyr::dot(f.n, verts[t[0]].p - centroid) < 0.0f) {
            if (!buildFace(t[0], t[2], t[1], f)) {
                return false;
            }
        }
        faces[nf++] = f;
    }

    auto findBest = [&]() noexcept -> int {
        int best = -1;
        float bestD = std::numeric_limits<float>::max();
        for (int i = 0; i < nf; ++i) {
            if (faces[i].alive && faces[i].d < bestD) {
                bestD = faces[i].d;
                best = i;
            }
        }
        return best;
    };

    const float convergeTol = 1e-2f * (cyskalyr::max)(1.0f, scale * 1e-3f); // cm
    const float visibleEps = 1e-6f * scale;

    for (int iter = 0; iter < kMaxIterations; ++iter) {
        const int best = findBest();
        if (best < 0) {
            return false;
        }
        const Face bf = faces[best];
        const GjkSimplexVertex w = minkowskiSupport(a, b, bf.n);
        const float sd = cyskalyr::dot(w.p, bf.n);
        if (sd - bf.d <= convergeTol) {
            break;
        }
        if (nv >= kMaxVerts) {
            break;
        }
        bool duplicate = false;
        for (int i = 0; i < nv; ++i) {
            if (cyskalyr::lengthSquared(verts[i].p - w.p) <= lenEpsSq * 1e-2f) {
                duplicate = true;
                break;
            }
        }
        if (duplicate) {
            break;
        }

        // Pass 1: find visible faces and the horizon (no mutation yet, so overflow aborts cleanly).
        bool visible[kMaxFaces] = {};
        uint8_t edges[kMaxEdges][2];
        int ne = 0;
        bool overflow = false;
        int visibleCount = 0;
        int deadCount = 0;
        for (int f = 0; f < nf && !overflow; ++f) {
            if (!faces[f].alive) {
                ++deadCount;
                continue;
            }
            const bool vis = (f == best) || cyskalyr::dot(faces[f].n, w.p - verts[faces[f].a].p) > visibleEps;
            if (!vis) continue;
            visible[f] = true;
            ++visibleCount;
            const uint8_t fe[3][2] = {{faces[f].a, faces[f].b}, {faces[f].b, faces[f].c}, {faces[f].c, faces[f].a}};
            for (const auto& e : fe) {
                int found = -1;
                for (int k = 0; k < ne; ++k) {
                    if (edges[k][0] == e[1] && edges[k][1] == e[0]) {
                        found = k;
                        break;
                    }
                }
                if (found >= 0) {
                    edges[found][0] = edges[ne - 1][0];
                    edges[found][1] = edges[ne - 1][1];
                    --ne;
                } else if (ne < kMaxEdges) {
                    edges[ne][0] = e[0];
                    edges[ne][1] = e[1];
                    ++ne;
                } else {
                    overflow = true;
                    break;
                }
            }
        }
        if (overflow || ne < 3) {
            break;
        }
        if (deadCount + visibleCount + (kMaxFaces - nf) < ne) {
            break; // face storage exhausted: keep the best face found so far
        }

        // Pass 2: build the new faces (horizon winding kept as is: no swaps) and validate them.
        verts[nv] = w;
        Face newFaces[kMaxEdges];
        bool degenerate = false;
        for (int k = 0; k < ne; ++k) {
            if (!buildFace(edges[k][0], edges[k][1], nv, newFaces[k])) {
                degenerate = true;
                break;
            }
        }
        if (degenerate) {
            break;
        }

        // Commit.
        ++nv;
        for (int f = 0; f < nf; ++f) {
            if (visible[f]) faces[f].alive = false;
        }
        int slot = 0;
        for (int k = 0; k < ne; ++k) {
            while (slot < nf && faces[slot].alive) ++slot;
            if (slot < nf) {
                faces[slot] = newFaces[k];
            } else {
                faces[nf++] = newFaces[k];
                slot = nf;
            }
        }
    }

    const int best = findBest();
    if (best < 0) {
        return false;
    }
    const Face& bf = faces[best];
    const cyskalyr::Vec3 va = verts[bf.a].p;
    const cyskalyr::Vec3 vb = verts[bf.b].p;
    const cyskalyr::Vec3 vc = verts[bf.c].p;
    const cyskalyr::Vec3 proj = bf.n * bf.d;
    const cyskalyr::Vec3 v0 = vb - va;
    const cyskalyr::Vec3 v1 = vc - va;
    const cyskalyr::Vec3 v2 = proj - va;
    const float d00 = cyskalyr::dot(v0, v0);
    const float d01 = cyskalyr::dot(v0, v1);
    const float d11 = cyskalyr::dot(v1, v1);
    const float d20 = cyskalyr::dot(v2, v0);
    const float d21 = cyskalyr::dot(v2, v1);
    const float denom = d00 * d11 - d01 * d01;
    float bw = 1.0f / 3.0f;
    float bu = 1.0f / 3.0f;
    float bv = 1.0f / 3.0f;
    if (cyskalyr::abs(denom) > 1e-4f) { // cm^4
        bu = cyskalyr::clamp((d11 * d20 - d01 * d21) / denom, 0.0f, 1.0f);
        bv = cyskalyr::clamp((d00 * d21 - d01 * d20) / denom, 0.0f, 1.0f);
        bw = cyskalyr::clamp(1.0f - bu - bv, 0.0f, 1.0f);
        const float sum = bw + bu + bv;
        if (sum > 1e-12f) {
            bw /= sum;
            bu /= sum;
            bv /= sum;
        }
    }
    out.normal = bf.n;
    out.depth = (cyskalyr::max)(bf.d, 0.0f);
    out.pointA = verts[bf.a].pA * bw + verts[bf.b].pA * bu + verts[bf.c].pA * bv;
    out.pointB = verts[bf.a].pB * bw + verts[bf.b].pB * bu + verts[bf.c].pB * bv;
    return true;
}

bool convexSignedDistance(
    const GjkConvex& a,
    const GjkConvex& b,
    float maxDistance,
    ConvexDistanceResult& out) noexcept {
    const float radii = a.radius + b.radius;
    const GjkResult g = gjkDistance(a, b, (maxDistance >= 0.0f) ? maxDistance + radii : -1.0f);
    if (!g.intersecting) {
        if (g.beyondMaxDistance) {
            return false;
        }
        const float sep = g.coreDistance - radii;
        if (maxDistance >= 0.0f && sep > maxDistance) {
            return false;
        }
        out.separation = sep;
        out.normal = g.normal;
        out.pointA = g.coreA + g.normal * a.radius;
        out.pointB = g.coreB - g.normal * b.radius;
        return true;
    }

    // Cores intersect: EPA on the full supports (re-run GJK on them when a core proxy was used).
    const bool coreUsed = (a.kind == GjkConvex::Kind::Core) || (b.kind == GjkConvex::Kind::Core);
    const GjkConvex fa = (a.kind == GjkConvex::Kind::Core) ? GjkConvex::fromShapeFull(*a.shape, a.transform) : a;
    const GjkConvex fb = (b.kind == GjkConvex::Kind::Core) ? GjkConvex::fromShapeFull(*b.shape, b.transform) : b;
    GjkResult gFull = g;
    if (coreUsed) {
        gFull = gjkDistance(fa, fb);
        if (!gFull.intersecting) {
            // Numerically touching full shapes.
            out.separation = gFull.coreDistance;
            out.normal = gFull.normal;
            out.pointA = gFull.coreA;
            out.pointB = gFull.coreB;
            return true;
        }
    }
    EpaResult e{};
    if (!epaPenetration(fa, fb, gFull, e)) {
        cyskalyr::Vec3 n = cyskalyr::normalizeOr(fb.center() - fa.center(), cyskalyr::Vec3::unitZ(), 1e-6f);
        out.normal = n;
        out.pointA = fa.support(n);
        out.pointB = fb.support(-n);
        out.separation = (cyskalyr::min)(0.0f, cyskalyr::dot(out.pointB - out.pointA, n));
        return true;
    }
    out.separation = -e.depth;
    out.normal = e.normal;
    out.pointA = e.pointA;
    out.pointB = e.pointB;
    return true;
}

namespace {

// ============================================================================
// Feature ids
// ============================================================================
// 32-bit featureId layout (non-overlapping fields):
//   [31..28] kind  (FeatureKind)
//   [27..16] faces (12 bits, kind specific: reference face 6 bits << 6 | incident face 6 bits)
//   [15.. 0] local (clip vertex id: [15..14] type 0=vertex 1=exit 2=enter, [13..7] clip plane, [6..0] vertex)
// The pair context (compound child path, mesh / heightfield triangle index) is then XOR-mixed in with a
// 32-bit hash (a bijection, so ids stay unique within a manifold), and collideShapes() finally renames any
// residual duplicate across the manifolds of the pair deterministically: ids are unique per body pair.
enum FeatureKind : uint32_t {
    kFeatSphereSphere = 1u,
    kFeatSphereBox = 2u,
    kFeatSphereCapsule = 3u,
    kFeatCapsuleCapsule = 4u,
    kFeatBoxFace = 5u,
    kFeatEdge = 6u,
    kFeatGjkPoint = 7u,
    kFeatPolyRefA = 8u,
    kFeatPolyRefB = 9u,
    kFeatCapsuleFace = 10u,
    kFeatSampled = 11u,
    kFeatSphereTri = 12u,
};

constexpr uint32_t makeFeature(uint32_t kind, uint32_t faces, uint32_t local) noexcept {
    return ((kind & 0xFu) << 28) | ((faces & 0xFFFu) << 16) | (local & 0xFFFFu);
}

constexpr uint32_t mix32(uint32_t h) noexcept {
    h ^= h >> 16;
    h *= 0x85EBCA6Bu;
    h ^= h >> 13;
    h *= 0xC2B2AE35u;
    h ^= h >> 16;
    return h;
}

constexpr uint32_t mixContext(uint32_t ctx, uint32_t value) noexcept {
    return mix32(ctx * 0x9E3779B1u + value + 0x7F4A7C15u);
}

constexpr uint32_t fold6(uint32_t v) noexcept {
    return (v < 64u) ? v : (mix32(v) & 0x3Fu);
}

constexpr uint32_t clipVertexId(uint32_t v) noexcept { return v & 0x7Fu; }
constexpr uint32_t clipExitId(uint32_t plane) noexcept { return 0x4000u | ((plane & 0x7Fu) << 7); }
constexpr uint32_t clipEnterId(uint32_t plane) noexcept { return 0x8000u | ((plane & 0x7Fu) << 7); }

inline void applyContext(ContactManifold& m, uint32_t ctx) noexcept {
    if (ctx == 0u) return;
    for (uint8_t i = 0; i < m.pointCount; ++i) {
        m.points[i].featureId ^= ctx;
    }
}

inline void flipManifold(ContactManifold& m) noexcept {
    m.normal = -m.normal;
    for (uint8_t i = 0; i < m.pointCount; ++i) {
        std::swap(m.points[i].localPointA, m.points[i].localPointB);
        std::swap(m.points[i].worldPointA, m.points[i].worldPointB);
    }
}

inline void finalizeLocalPoints(ContactManifold& m, const cyskalyr::RigidTransform& tfA, const cyskalyr::RigidTransform& tfB) noexcept {
    for (uint8_t i = 0; i < m.pointCount; ++i) {
        m.points[i].localPointA = cyskalyr::inverseTransformPoint(tfA, m.points[i].worldPointA);
        m.points[i].localPointB = cyskalyr::inverseTransformPoint(tfB, m.points[i].worldPointB);
    }
}

inline void pushPoint(ContactManifold& m, const cyskalyr::Vec3& wA, const cyskalyr::Vec3& wB, float sep, uint32_t fid) noexcept {
    ContactPoint cp{};
    cp.worldPointA = wA;
    cp.worldPointB = wB;
    cp.separation = sep;
    cp.featureId = fid;
    m.addPoint(cp);
}

void closestPointsOnSegments(
    const cyskalyr::Vec3& p1,
    const cyskalyr::Vec3& q1,
    const cyskalyr::Vec3& p2,
    const cyskalyr::Vec3& q2,
    cyskalyr::Vec3& outC1,
    cyskalyr::Vec3& outC2) noexcept {
    const cyskalyr::Vec3 d1 = q1 - p1;
    const cyskalyr::Vec3 d2 = q2 - p2;
    const cyskalyr::Vec3 r = p1 - p2;
    const float a = cyskalyr::dot(d1, d1);
    const float e = cyskalyr::dot(d2, d2);
    const float f = cyskalyr::dot(d2, r);

    float s = 0.0f;
    float t = 0.0f;
    if (a <= kLengthSqEpsilon && e <= kLengthSqEpsilon) {
        outC1 = p1;
        outC2 = p2;
        return;
    }
    if (a <= kLengthSqEpsilon) {
        t = cyskalyr::clamp(f / e, 0.0f, 1.0f);
    } else {
        const float c = cyskalyr::dot(d1, r);
        if (e <= kLengthSqEpsilon) {
            s = cyskalyr::clamp(-c / a, 0.0f, 1.0f);
        } else {
            const float b = cyskalyr::dot(d1, d2);
            const float denom = a * e - b * b;
            if (denom > 1e-4f) { // cm^4
                s = cyskalyr::clamp((b * f - c * e) / denom, 0.0f, 1.0f);
            } else {
                s = 0.0f;
            }
            t = (b * s + f) / e;
            if (t < 0.0f) {
                t = 0.0f;
                s = cyskalyr::clamp(-c / a, 0.0f, 1.0f);
            } else if (t > 1.0f) {
                t = 1.0f;
                s = cyskalyr::clamp((b - c) / a, 0.0f, 1.0f);
            }
        }
    }
    outC1 = p1 + d1 * s;
    outC2 = p2 + d2 * t;
}

// Closest point on triangle (a, b, c) to p, plus feature classification:
// featureMask: 0 = interior face, 1 = edge0(a,b), 2 = edge1(b,c), 4 = edge2(c,a), 3/5/6 = vertex
cyskalyr::Vec3 closestPointOnTriangle(
    const cyskalyr::Vec3& p,
    const cyskalyr::Vec3& a,
    const cyskalyr::Vec3& b,
    const cyskalyr::Vec3& c,
    uint8_t& outFeatureMask) noexcept {
    const cyskalyr::Vec3 ab = b - a;
    const cyskalyr::Vec3 ac = c - a;
    const cyskalyr::Vec3 ap = p - a;
    const float d1 = cyskalyr::dot(ab, ap);
    const float d2 = cyskalyr::dot(ac, ap);
    if (d1 <= 0.0f && d2 <= 0.0f) { outFeatureMask = 0x5u; return a; }

    const cyskalyr::Vec3 bp = p - b;
    const float d3 = cyskalyr::dot(ab, bp);
    const float d4 = cyskalyr::dot(ac, bp);
    if (d3 >= 0.0f && d4 <= d3) { outFeatureMask = 0x3u; return b; }

    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        const float v = d1 / (d1 - d3);
        outFeatureMask = 0x1u;
        return a + ab * v;
    }

    const cyskalyr::Vec3 cp = p - c;
    const float d5 = cyskalyr::dot(ab, cp);
    const float d6 = cyskalyr::dot(ac, cp);
    if (d6 >= 0.0f && d5 <= d6) { outFeatureMask = 0x6u; return c; }

    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        const float w = d2 / (d2 - d6);
        outFeatureMask = 0x4u;
        return a + ac * w;
    }

    const float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
        const float w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        outFeatureMask = 0x2u;
        return b + (c - b) * w;
    }

    const float sum = va + vb + vc;
    if (!(cyskalyr::abs(sum) > 1e-4f)) { // cm^4
        outFeatureMask = 0x1u;
        return a;
    }
    const float denom = 1.0f / sum;
    const float v = vb * denom;
    const float w = vc * denom;
    outFeatureMask = 0u;
    return a + ab * v + ac * w;
}

// ============================================================================
// Analytic primitive pairs
// ============================================================================
bool collideSphereSphere(
    const SphereShape& a,
    const cyskalyr::RigidTransform& tfA,
    const SphereShape& b,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3 d = tfB.translation - tfA.translation;
    const float distSq = cyskalyr::lengthSquared(d);
    const float rSum = a.radius() + b.radius();
    const float maxD = rSum + specDist;
    if (distSq > maxD * maxD) {
        return false;
    }
    const float dist = cyskalyr::sqrt(distSq);
    const cyskalyr::Vec3 n = (dist > kLengthEpsilon) ? (d * (1.0f / dist)) : cyskalyr::Vec3::unitZ();
    out.normal = n;
    pushPoint(out, tfA.translation + n * a.radius(), tfB.translation - n * b.radius(), dist - rSum,
              makeFeature(kFeatSphereSphere, 0, 0));
    return true;
}

bool collideSphereBox(
    const SphereShape& sphere,
    const cyskalyr::RigidTransform& tfS,
    const BoxShape& box,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3 sLocal = cyskalyr::inverseTransformPoint(tfB, tfS.translation);
    const cyskalyr::Vec3 he = box.halfExtents();
    const cyskalyr::Vec3 clamped = cyskalyr::clamp(sLocal, -he, he);
    const cyskalyr::Vec3 diff = sLocal - clamped;
    const float distSq = cyskalyr::lengthSquared(diff);
    const float maxD = sphere.radius() + specDist;
    if (distSq > maxD * maxD) {
        return false;
    }

    cyskalyr::Vec3 localNormal;
    float separation;
    cyskalyr::Vec3 localBoxPt = clamped;

    if (distSq > kLengthSqEpsilon) {
        const float dist = cyskalyr::sqrt(distSq);
        localNormal = -(diff * (1.0f / dist));
        separation = dist - sphere.radius();
    } else {
        float minPen = he.x - cyskalyr::abs(sLocal.x);
        int axis = 0;
        const float penY = he.y - cyskalyr::abs(sLocal.y);
        if (penY < minPen) { minPen = penY; axis = 1; }
        const float penZ = he.z - cyskalyr::abs(sLocal.z);
        if (penZ < minPen) { minPen = penZ; axis = 2; }

        localNormal = cyskalyr::Vec3::zero();
        const float sign = (sLocal[axis] >= 0.0f) ? 1.0f : -1.0f;
        localNormal[axis] = -sign;
        localBoxPt[axis] = sign * he[axis];
        separation = -(minPen + sphere.radius());
    }

    const cyskalyr::Vec3 worldNormal = cyskalyr::normalizeOr(cyskalyr::transformDirection(tfB, localNormal), cyskalyr::Vec3::unitZ(), 1e-6f);
    out.normal = worldNormal;
    pushPoint(out, tfS.translation + worldNormal * sphere.radius(), cyskalyr::transformPoint(tfB, localBoxPt), separation,
              makeFeature(kFeatSphereBox, 0, 0));
    return true;
}

bool collideSphereCapsule(
    const SphereShape& sphere,
    const cyskalyr::RigidTransform& tfS,
    const CapsuleShape& cap,
    const cyskalyr::RigidTransform& tfC,
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3 sLocal = cyskalyr::inverseTransformPoint(tfC, tfS.translation);
    const float clampedZ = cyskalyr::clamp(sLocal.z, -cap.halfHeight(), cap.halfHeight());
    const cyskalyr::Vec3 capPtWorld = cyskalyr::transformPoint(tfC, {0.0f, 0.0f, clampedZ});
    const cyskalyr::Vec3 d = capPtWorld - tfS.translation;
    const float distSq = cyskalyr::lengthSquared(d);
    const float rSum = sphere.radius() + cap.radius();
    const float maxD = rSum + specDist;
    if (distSq > maxD * maxD) {
        return false;
    }
    const float dist = cyskalyr::sqrt(distSq);
    const cyskalyr::Vec3 n = (dist > kLengthEpsilon) ? (d * (1.0f / dist)) : cyskalyr::Vec3::unitZ();
    out.normal = n;
    pushPoint(out, tfS.translation + n * sphere.radius(), capPtWorld - n * cap.radius(), dist - rSum,
              makeFeature(kFeatSphereCapsule, 0, 0));
    return true;
}

bool collideCapsuleCapsule(
    const CapsuleShape& a,
    const cyskalyr::RigidTransform& tfA,
    const CapsuleShape& b,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3 a0 = cyskalyr::transformPoint(tfA, {0.0f, 0.0f, -a.halfHeight()});
    const cyskalyr::Vec3 a1 = cyskalyr::transformPoint(tfA, {0.0f, 0.0f, a.halfHeight()});
    const cyskalyr::Vec3 b0 = cyskalyr::transformPoint(tfB, {0.0f, 0.0f, -b.halfHeight()});
    const cyskalyr::Vec3 b1 = cyskalyr::transformPoint(tfB, {0.0f, 0.0f, b.halfHeight()});

    cyskalyr::Vec3 cA, cB;
    closestPointsOnSegments(a0, a1, b0, b1, cA, cB);
    const cyskalyr::Vec3 d = cB - cA;
    const float distSq = cyskalyr::lengthSquared(d);
    const float rSum = a.radius() + b.radius();
    const float maxD = rSum + specDist;
    if (distSq > maxD * maxD) {
        return false;
    }
    const float dist = cyskalyr::sqrt(distSq);
    const cyskalyr::Vec3 n = (dist > kLengthEpsilon) ? (d * (1.0f / dist)) : cyskalyr::Vec3::unitZ();
    out.normal = n;
    pushPoint(out, cA + n * a.radius(), cB - n * b.radius(), dist - rSum, makeFeature(kFeatCapsuleCapsule, 0, 0));
    return true;
}

// ============================================================================
// Polygon clipping
// ============================================================================
// Hull faces larger than kMaxFaceVerts are reduced deterministically (evenly strided vertex subset, still
// convex). Clip buffers are sized for the worst case: each clip plane adds at most one vertex to a convex
// polygon, so incident (<= kMaxFaceVerts) + reference planes (<= kMaxFaceVerts) never overflows.
constexpr int kMaxFaceVerts = 64;
constexpr int kMaxClipVerts = 2 * kMaxFaceVerts + 8;

struct ClipVert {
    cyskalyr::Vec3 p;
    uint32_t id; // 16-bit local clip id (see clipVertexId / clipExitId / clipEnterId)
};

// Sutherland-Hodgman clip against half-space dot(planeNormal, p) <= planeOffset.
int clipPolygonAgainstPlane(
    const ClipVert* inVerts,
    int inCount,
    const cyskalyr::Vec3& planeNormal,
    float planeOffset,
    uint32_t planeIndex,
    ClipVert* outVerts) noexcept {
    int outCount = 0;
    if (inCount <= 0) return 0;

    ClipVert prev = inVerts[inCount - 1];
    float prevDist = cyskalyr::dot(planeNormal, prev.p) - planeOffset;

    for (int i = 0; i < inCount; ++i) {
        const ClipVert cur = inVerts[i];
        const float curDist = cyskalyr::dot(planeNormal, cur.p) - planeOffset;
        const bool prevIn = prevDist <= 0.0f;
        const bool curIn = curDist <= 0.0f;

        if (prevIn && curIn) {
            outVerts[outCount++] = cur;
        } else if (prevIn && !curIn) {
            const float denom = prevDist - curDist;
            const float alpha = (cyskalyr::abs(denom) > 1e-10f) ? (prevDist / denom) : 0.0f; // cm
            outVerts[outCount++] = ClipVert{prev.p + (cur.p - prev.p) * alpha, clipExitId(planeIndex)};
        } else if (!prevIn && curIn) {
            const float denom = prevDist - curDist;
            const float alpha = (cyskalyr::abs(denom) > 1e-10f) ? (prevDist / denom) : 0.0f; // cm
            outVerts[outCount++] = ClipVert{prev.p + (cur.p - prev.p) * alpha, clipEnterId(planeIndex)};
            outVerts[outCount++] = cur;
        }

        prev = cur;
        prevDist = curDist;
    }
    return outCount;
}

// Clips `inc` against the side planes of the convex reference polygon `ref` (normal refN).
// Returns the resulting vertex count; the result lives in *outPoly (one of bufA / bufB).
int clipAgainstReference(
    const ClipVert* ref,
    int refCount,
    const cyskalyr::Vec3& refN,
    const ClipVert* inc,
    int incCount,
    ClipVert* bufA,
    ClipVert* bufB,
    const ClipVert** outPoly) noexcept {
    cyskalyr::Vec3 centroid = cyskalyr::Vec3::zero();
    for (int i = 0; i < refCount; ++i) {
        centroid += ref[i].p;
    }
    centroid = centroid * (1.0f / static_cast<float>(refCount));

    for (int i = 0; i < incCount; ++i) {
        bufA[i] = inc[i];
    }
    ClipVert* cur = bufA;
    ClipVert* nxt = bufB;
    int count = incCount;
    for (int e = 0; e < refCount && count > 0; ++e) {
        const cyskalyr::Vec3& p0 = ref[e].p;
        const cyskalyr::Vec3& p1 = ref[(e + 1) % refCount].p;
        cyskalyr::Vec3 edgeN = cyskalyr::cross(p1 - p0, refN);
        const float lenSq = cyskalyr::lengthSquared(edgeN);
        if (lenSq <= kLengthSqEpsilon) continue;
        edgeN = edgeN * (1.0f / cyskalyr::sqrt(lenSq));
        // Winding-independent: the side plane normal must point away from the polygon interior.
        if (cyskalyr::dot(edgeN, centroid - p0) > 0.0f) {
            edgeN = -edgeN;
        }
        count = clipPolygonAgainstPlane(cur, count, edgeN, cyskalyr::dot(edgeN, p0), static_cast<uint32_t>(e), nxt);
        std::swap(cur, nxt);
    }
    *outPoly = cur;
    return count;
}

// Box face (in an arbitrary frame) whose outward normal is most aligned with dir.
int boxFacePolygon(
    const cyskalyr::Vec3& he,
    const cyskalyr::RigidTransform& tf,
    const cyskalyr::Vec3& dir,
    ClipVert outPoly[4],
    cyskalyr::Vec3& outFaceNormal,
    float& outFaceOffset,
    uint32_t& outFaceId) noexcept {
    const cyskalyr::Mat3 rot = cyskalyr::Mat3::fromQuat(tf.rotation);
    int bestAx = 0;
    float bestDot = -2.0f;
    float bestSign = 1.0f;
    for (int i = 0; i < 3; ++i) {
        const float d = cyskalyr::dot(rot[i], dir);
        if (d > bestDot) { bestDot = d; bestAx = i; bestSign = 1.0f; }
        if (-d > bestDot) { bestDot = -d; bestAx = i; bestSign = -1.0f; }
    }
    outFaceNormal = rot[bestAx] * bestSign;
    outFaceOffset = cyskalyr::dot(tf.translation, outFaceNormal) + he[bestAx];
    outFaceId = static_cast<uint32_t>(bestAx * 2 + (bestSign > 0.0f ? 0 : 1));
    const int uAx = (bestAx + 1) % 3;
    const int vAx = (bestAx + 2) % 3;
    const cyskalyr::Vec3 c = tf.translation + outFaceNormal * he[bestAx];
    const cyskalyr::Vec3 u = rot[uAx] * he[uAx];
    const cyskalyr::Vec3 v = rot[vAx] * he[vAx];
    outPoly[0] = {c - u - v, clipVertexId(0)};
    outPoly[1] = {c + u - v, clipVertexId(1)};
    outPoly[2] = {c + u + v, clipVertexId(2)};
    outPoly[3] = {c - u + v, clipVertexId(3)};
    return 4;
}

// ============================================================================
// Box-Box SAT + clipping
// ============================================================================
bool collideBoxBox(
    const BoxShape& boxA,
    const cyskalyr::RigidTransform& tfA,
    const BoxShape& boxB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Mat3 rotA = cyskalyr::Mat3::fromQuat(tfA.rotation);
    const cyskalyr::Mat3 rotB = cyskalyr::Mat3::fromQuat(tfB.rotation);
    const cyskalyr::Vec3 extA = boxA.halfExtents();
    const cyskalyr::Vec3 extB = boxB.halfExtents();
    const cyskalyr::Vec3 d = tfB.translation - tfA.translation;

    auto projectExtent = [](const cyskalyr::Mat3& rot, const cyskalyr::Vec3& ext, const cyskalyr::Vec3& axis) noexcept -> float {
        return cyskalyr::abs(cyskalyr::dot(rot.c0, axis)) * ext.x
             + cyskalyr::abs(cyskalyr::dot(rot.c1, axis)) * ext.y
             + cyskalyr::abs(cyskalyr::dot(rot.c2, axis)) * ext.z;
    };

    float maxSep = -std::numeric_limits<float>::max();
    int bestAxis = -1; // 0..2: face A, 3..5: face B, 6..14: edge-edge
    cyskalyr::Vec3 bestNormal = cyskalyr::Vec3::unitZ();

    for (int i = 0; i < 3; ++i) {
        cyskalyr::Vec3 axis = rotA[i];
        const float centerDist = cyskalyr::dot(d, axis);
        if (centerDist < 0.0f) axis = -axis;
        const float sep = cyskalyr::abs(centerDist) - (extA[i] + projectExtent(rotB, extB, axis));
        if (sep > specDist) return false;
        if (sep > maxSep) {
            maxSep = sep;
            bestAxis = i;
            bestNormal = axis;
        }
    }

    for (int i = 0; i < 3; ++i) {
        cyskalyr::Vec3 axis = rotB[i];
        const float centerDist = cyskalyr::dot(d, axis);
        if (centerDist < 0.0f) axis = -axis;
        const float sep = cyskalyr::abs(centerDist) - (projectExtent(rotA, extA, axis) + extB[i]);
        if (sep > specDist) return false;
        if (sep > maxSep + 1e-3f) { // cm
            maxSep = sep;
            bestAxis = 3 + i;
            bestNormal = axis;
        }
    }

    const float bestFaceSep = maxSep;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            cyskalyr::Vec3 axis = cyskalyr::cross(rotA[i], rotB[j]);
            const float lenSq = cyskalyr::lengthSquared(axis);
            if (lenSq <= 1e-6f) continue;
            axis = axis * (1.0f / cyskalyr::sqrt(lenSq));
            if (cyskalyr::dot(d, axis) < 0.0f) axis = -axis;
            const float sep = cyskalyr::abs(cyskalyr::dot(d, axis))
                - (projectExtent(rotA, extA, axis) + projectExtent(rotB, extB, axis));
            if (sep > specDist) return false;
            if (sep > maxSep && sep > bestFaceSep + 0.5f) { // cm
                maxSep = sep;
                bestAxis = 6 + i * 3 + j;
                bestNormal = axis;
            }
        }
    }

    out.normal = bestNormal;

    if (bestAxis >= 6) {
        const int edgeA = (bestAxis - 6) / 3;
        const int edgeB = (bestAxis - 6) % 3;

        cyskalyr::Vec3 ptA = tfA.translation;
        for (int k = 0; k < 3; ++k) {
            if (k == edgeA) continue;
            const cyskalyr::Vec3 ax = rotA[k];
            ptA += ax * ((cyskalyr::dot(ax, bestNormal) >= 0.0f) ? extA[k] : -extA[k]);
        }
        cyskalyr::Vec3 ptB = tfB.translation;
        for (int k = 0; k < 3; ++k) {
            if (k == edgeB) continue;
            const cyskalyr::Vec3 ax = rotB[k];
            ptB += ax * ((cyskalyr::dot(ax, bestNormal) <= 0.0f) ? extB[k] : -extB[k]);
        }

        const cyskalyr::Vec3 dirA = rotA[edgeA] * extA[edgeA];
        const cyskalyr::Vec3 dirB = rotB[edgeB] * extB[edgeB];
        cyskalyr::Vec3 cA, cB;
        closestPointsOnSegments(ptA - dirA, ptA + dirA, ptB - dirB, ptB + dirB, cA, cB);
        pushPoint(out, cA, cB, maxSep, makeFeature(kFeatEdge, 0, static_cast<uint32_t>(bestAxis)));
        return true;
    }

    const bool refIsA = (bestAxis < 3);
    const cyskalyr::RigidTransform& tfRef = refIsA ? tfA : tfB;
    const cyskalyr::RigidTransform& tfInc = refIsA ? tfB : tfA;
    const cyskalyr::Mat3& rotRef = refIsA ? rotA : rotB;
    const cyskalyr::Mat3& rotInc = refIsA ? rotB : rotA;
    const cyskalyr::Vec3& extRef = refIsA ? extA : extB;
    const cyskalyr::Vec3& extInc = refIsA ? extB : extA;
    const int refAxisIdx = refIsA ? bestAxis : (bestAxis - 3);
    const cyskalyr::Vec3 refNormal = refIsA ? bestNormal : -bestNormal;

    int incAxis = 0;
    float minDot = std::numeric_limits<float>::max();
    float incSign = 1.0f;
    for (int i = 0; i < 3; ++i) {
        const float dPos = cyskalyr::dot(rotInc[i], refNormal);
        if (dPos < minDot) { minDot = dPos; incAxis = i; incSign = 1.0f; }
        if (-dPos < minDot) { minDot = -dPos; incAxis = i; incSign = -1.0f; }
    }

    const int incU = (incAxis + 1) % 3;
    const int incV = (incAxis + 2) % 3;
    const cyskalyr::Vec3 incCenter = tfInc.translation + rotInc[incAxis] * (incSign * extInc[incAxis]);
    const cyskalyr::Vec3 uVec = rotInc[incU] * extInc[incU];
    const cyskalyr::Vec3 vVec = rotInc[incV] * extInc[incV];

    // 4 incident vertices + 4 clip planes => at most 8 vertices.
    ClipVert polyA[16];
    ClipVert polyB[16];
    polyA[0] = {incCenter - uVec - vVec, clipVertexId(0)};
    polyA[1] = {incCenter + uVec - vVec, clipVertexId(1)};
    polyA[2] = {incCenter + uVec + vVec, clipVertexId(2)};
    polyA[3] = {incCenter - uVec + vVec, clipVertexId(3)};
    int count = 4;

    const int refU = (refAxisIdx + 1) % 3;
    const int refV = (refAxisIdx + 2) % 3;
    const cyskalyr::Vec3 refUAxis = rotRef[refU];
    const cyskalyr::Vec3 refVAxis = rotRef[refV];
    const float refCenterU = cyskalyr::dot(tfRef.translation, refUAxis);
    const float refCenterV = cyskalyr::dot(tfRef.translation, refVAxis);

    count = clipPolygonAgainstPlane(polyA, count, refUAxis, refCenterU + extRef[refU], 0u, polyB);
    count = clipPolygonAgainstPlane(polyB, count, -refUAxis, -refCenterU + extRef[refU], 1u, polyA);
    count = clipPolygonAgainstPlane(polyA, count, refVAxis, refCenterV + extRef[refV], 2u, polyB);
    count = clipPolygonAgainstPlane(polyB, count, -refVAxis, -refCenterV + extRef[refV], 3u, polyA);

    const uint32_t faces = (static_cast<uint32_t>(bestAxis) << 6)
        | static_cast<uint32_t>(incAxis * 2 + (incSign > 0.0f ? 0 : 1));
    const float refPlaneOffset = cyskalyr::dot(tfRef.translation, refNormal) + extRef[refAxisIdx];
    for (int i = 0; i < count; ++i) {
        const float sep = cyskalyr::dot(refNormal, polyA[i].p) - refPlaneOffset;
        if (sep <= specDist) {
            const cyskalyr::Vec3 projOnRef = polyA[i].p - refNormal * sep;
            if (refIsA) {
                pushPoint(out, projOnRef, polyA[i].p, sep, makeFeature(kFeatBoxFace, faces, polyA[i].id));
            } else {
                pushPoint(out, polyA[i].p, projOnRef, sep, makeFeature(kFeatBoxFace, faces, polyA[i].id));
            }
        }
    }
    return out.pointCount > 0;
}

/// Separation of two boxes along SAT axis k of collideBoxBox (0..2 faces of A, 3..5 faces of B, 6..14 edge
/// pairs), computed with the very same operations, so `> specDist` here means collideBoxBox returns false.
/// A degenerate edge axis (skipped by collideBoxBox) gives -max.
float boxBoxAxisSeparation(
    const BoxShape& boxA,
    const cyskalyr::RigidTransform& tfA,
    const BoxShape& boxB,
    const cyskalyr::RigidTransform& tfB,
    int k) noexcept {
    const cyskalyr::Mat3 rotA = cyskalyr::Mat3::fromQuat(tfA.rotation);
    const cyskalyr::Mat3 rotB = cyskalyr::Mat3::fromQuat(tfB.rotation);
    const cyskalyr::Vec3 extA = boxA.halfExtents();
    const cyskalyr::Vec3 extB = boxB.halfExtents();
    const cyskalyr::Vec3 d = tfB.translation - tfA.translation;

    auto projectExtent = [](const cyskalyr::Mat3& rot, const cyskalyr::Vec3& ext, const cyskalyr::Vec3& axis) noexcept -> float {
        return cyskalyr::abs(cyskalyr::dot(rot.c0, axis)) * ext.x
             + cyskalyr::abs(cyskalyr::dot(rot.c1, axis)) * ext.y
             + cyskalyr::abs(cyskalyr::dot(rot.c2, axis)) * ext.z;
    };

    if (k < 3) {
        const int i = k;
        cyskalyr::Vec3 axis = rotA[i];
        const float centerDist = cyskalyr::dot(d, axis);
        if (centerDist < 0.0f) axis = -axis;
        return cyskalyr::abs(centerDist) - (extA[i] + projectExtent(rotB, extB, axis));
    }
    if (k < 6) {
        const int i = k - 3;
        cyskalyr::Vec3 axis = rotB[i];
        const float centerDist = cyskalyr::dot(d, axis);
        if (centerDist < 0.0f) axis = -axis;
        return cyskalyr::abs(centerDist) - (projectExtent(rotA, extA, axis) + extB[i]);
    }
    const int i = (k - 6) / 3;
    const int j = (k - 6) % 3;
    cyskalyr::Vec3 axis = cyskalyr::cross(rotA[i], rotB[j]);
    const float lenSq = cyskalyr::lengthSquared(axis);
    if (lenSq <= 1e-6f) return -std::numeric_limits<float>::max();
    axis = axis * (1.0f / cyskalyr::sqrt(lenSq));
    if (cyskalyr::dot(d, axis) < 0.0f) axis = -axis;
    return cyskalyr::abs(cyskalyr::dot(d, axis))
        - (projectExtent(rotA, extA, axis) + projectExtent(rotB, extB, axis));
}

// ============================================================================
// General convex pairs (GJK distance / EPA + face clipping)
// ============================================================================

/// A convex participant: a convex Shape placed by tf, or a triangle given in the pair frame.
/// Triangles are handled explicitly (never disguised as another ShapeType).
struct ConvexView {
    const Shape* shape = nullptr;
    cyskalyr::RigidTransform tf = cyskalyr::RigidTransform::identity();
    const cyskalyr::Vec3* tri = nullptr;

    [[nodiscard]] bool isTriangle() const noexcept { return tri != nullptr; }
    [[nodiscard]] bool isPolytope() const noexcept {
        return tri != nullptr || shape->type() == ShapeType::Box || shape->type() == ShapeType::ConvexHull;
    }
    [[nodiscard]] bool isCapsule() const noexcept { return tri == nullptr && shape->type() == ShapeType::Capsule; }
    [[nodiscard]] bool isCylinder() const noexcept { return tri == nullptr && shape->type() == ShapeType::Cylinder; }
    [[nodiscard]] GjkConvex core() const noexcept {
        return tri ? GjkConvex::fromPoints(tri, 3) : GjkConvex::fromShapeCore(*shape, tf);
    }
    [[nodiscard]] GjkConvex full() const noexcept {
        return tri ? GjkConvex::fromPoints(tri, 3) : GjkConvex::fromShapeFull(*shape, tf);
    }
};

// Face of a polytope view whose outward normal is most aligned with dir. Returns vertex count (0 if none).
int extractFace(
    const ConvexView& v,
    const cyskalyr::Vec3& dir,
    ClipVert* outPoly,
    cyskalyr::Vec3& outN,
    float& outOff,
    uint32_t& outFaceId) noexcept {
    if (v.tri) {
        cyskalyr::Vec3 n = cyskalyr::cross(v.tri[1] - v.tri[0], v.tri[2] - v.tri[0]);
        const float lenSq = cyskalyr::lengthSquared(n);
        if (lenSq <= 1e-4f) return 0; // cm^4
        n = n * (1.0f / cyskalyr::sqrt(lenSq));
        outFaceId = 0;
        if (cyskalyr::dot(n, dir) < 0.0f) {
            n = -n;
            outFaceId = 1;
        }
        outN = n;
        outOff = cyskalyr::dot(n, v.tri[0]);
        for (int k = 0; k < 3; ++k) {
            outPoly[k] = {v.tri[k], clipVertexId(static_cast<uint32_t>(k))};
        }
        return 3;
    }
    const ShapeType t = v.shape->type();
    if (t == ShapeType::Box) {
        const auto& box = static_cast<const BoxShape&>(*v.shape);
        return boxFacePolygon(box.halfExtents(), v.tf, dir, outPoly, outN, outOff, outFaceId);
    }
    if (t == ShapeType::ConvexHull) {
        const auto& hull = static_cast<const ConvexHullShape&>(*v.shape);
        if (hull.faces().empty()) return 0;
        const cyskalyr::Vec3 localTarget = cyskalyr::inverseTransformDirection(v.tf, dir);
        size_t bestIdx = 0;
        float bestDot = -std::numeric_limits<float>::max();
        for (size_t i = 0; i < hull.faces().size(); ++i) {
            const float d = cyskalyr::dot(hull.faces()[i].normal, localTarget);
            if (d > bestDot) { bestDot = d; bestIdx = i; }
        }
        const auto& face = hull.faces()[bestIdx];
        if (face.indexCount < 3) return 0;
        outN = cyskalyr::normalizeOr(cyskalyr::transformDirection(v.tf, face.normal), dir, 1e-6f);
        const uint32_t total = face.indexCount;
        const uint32_t cnt = (std::min)(total, static_cast<uint32_t>(kMaxFaceVerts));
        for (uint32_t k = 0; k < cnt; ++k) {
            // Deterministic reduction for oversized faces: evenly strided subset (still convex).
            const uint32_t src = (total <= static_cast<uint32_t>(kMaxFaceVerts))
                ? k
                : static_cast<uint32_t>((static_cast<uint64_t>(k) * total) / static_cast<uint64_t>(cnt));
            const uint32_t vi = hull.faceIndices()[face.firstIndex + src];
            outPoly[k] = {cyskalyr::transformPoint(v.tf, hull.vertices()[vi]), clipVertexId(k)};
        }
        outOff = cyskalyr::dot(outN, outPoly[0].p);
        outFaceId = static_cast<uint32_t>(bestIdx);
        return static_cast<int>(cnt);
    }
    return 0;
}

// Face-face clipping manifold between two polytopes. n points from A toward B.
bool buildPolytopeManifold(
    const ConvexView& A,
    const ConvexView& B,
    const cyskalyr::Vec3& n,
    float specDist,
    bool preferB,
    ContactManifold& out) noexcept {
    ClipVert faceA[kMaxFaceVerts];
    ClipVert faceB[kMaxFaceVerts];
    cyskalyr::Vec3 nA{}, nB{};
    float offA = 0.0f, offB = 0.0f;
    uint32_t idA = 0, idB = 0;
    const int cntA = extractFace(A, n, faceA, nA, offA, idA);
    const int cntB = extractFace(B, -n, faceB, nB, offB, idB);
    if (cntA < 3 || cntB < 3) {
        return false;
    }
    const float alignA = cyskalyr::dot(nA, n);
    const float alignB = -cyskalyr::dot(nB, n);
    constexpr float kMinAlign = 0.7f;   // below ~45 degrees this is an edge contact
    constexpr float kRefBias = 0.02f;   // deterministic preference to avoid ref-face flip-flop
    const bool refIsA = preferB ? (alignA > alignB + kRefBias) : (alignA + kRefBias >= alignB);
    const float refAlign = refIsA ? alignA : alignB;
    if (refAlign < kMinAlign) {
        return false;
    }

    const ClipVert* ref = refIsA ? faceA : faceB;
    const int refCnt = refIsA ? cntA : cntB;
    const cyskalyr::Vec3 refN = refIsA ? nA : nB;
    const float refOff = refIsA ? offA : offB;
    const ClipVert* inc = refIsA ? faceB : faceA;
    const int incCnt = refIsA ? cntB : cntA;

    ClipVert bufA[kMaxClipVerts];
    ClipVert bufB[kMaxClipVerts];
    const ClipVert* res = nullptr;
    const int resCnt = clipAgainstReference(ref, refCnt, refN, inc, incCnt, bufA, bufB, &res);
    if (resCnt <= 0) {
        return false;
    }

    const uint32_t kind = refIsA ? kFeatPolyRefA : kFeatPolyRefB;
    const uint32_t faces = (fold6(refIsA ? idA : idB) << 6) | fold6(refIsA ? idB : idA);
    ContactManifold m{};
    m.normal = refIsA ? refN : -refN;
    for (int i = 0; i < resCnt; ++i) {
        const float sep = cyskalyr::dot(refN, res[i].p) - refOff;
        if (sep > specDist) continue;
        const cyskalyr::Vec3 onRef = res[i].p - refN * sep;
        if (refIsA) {
            pushPoint(m, onRef, res[i].p, sep, makeFeature(kind, faces, res[i].id));
        } else {
            pushPoint(m, res[i].p, onRef, sep, makeFeature(kind, faces, res[i].id));
        }
    }
    if (m.pointCount == 0) {
        return false;
    }
    out = m; // clipped points REPLACE the single GJK/EPA point (no interior point stealing a corner slot)
    return true;
}

// Capsule lying on a polytope face: clip the core segment against the face side planes (up to 2 points).
bool buildCapsuleFaceManifold(
    const ConvexView& capV,
    const ConvexView& polyV,
    bool capsuleIsA,
    const cyskalyr::Vec3& nAtoB,
    float specDist,
    ContactManifold& out) noexcept {
    const auto& cap = static_cast<const CapsuleShape&>(*capV.shape);
    const cyskalyr::Vec3 c0 = cyskalyr::transformPoint(capV.tf, {0.0f, 0.0f, -cap.halfHeight()});
    const cyskalyr::Vec3 c1 = cyskalyr::transformPoint(capV.tf, {0.0f, 0.0f, cap.halfHeight()});
    const cyskalyr::Vec3 seg = c1 - c0;
    const float segLenSq = cyskalyr::lengthSquared(seg);
    if (segLenSq <= 1e-4f) { // cm^2
        return false;
    }
    const cyskalyr::Vec3 towardCapsule = capsuleIsA ? -nAtoB : nAtoB;
    ClipVert face[kMaxFaceVerts];
    cyskalyr::Vec3 faceN{};
    float faceOff = 0.0f;
    uint32_t faceId = 0;
    const int cnt = extractFace(polyV, towardCapsule, face, faceN, faceOff, faceId);
    if (cnt < 3 || cyskalyr::dot(faceN, towardCapsule) < 0.95f) {
        return false;
    }
    if (cyskalyr::abs(cyskalyr::dot(seg, faceN)) > 0.3f * cyskalyr::sqrt(segLenSq)) {
        return false; // not lying on the face: the single closest point is the right manifold
    }

    cyskalyr::Vec3 centroid = cyskalyr::Vec3::zero();
    for (int i = 0; i < cnt; ++i) centroid += face[i].p;
    centroid = centroid * (1.0f / static_cast<float>(cnt));

    float t0 = 0.0f;
    float t1 = 1.0f;
    uint32_t id0 = clipVertexId(0);
    uint32_t id1 = clipVertexId(1);
    for (int e = 0; e < cnt; ++e) {
        const cyskalyr::Vec3& p0 = face[e].p;
        const cyskalyr::Vec3& p1 = face[(e + 1) % cnt].p;
        cyskalyr::Vec3 en = cyskalyr::cross(p1 - p0, faceN);
        const float lenSq = cyskalyr::lengthSquared(en);
        if (lenSq <= kLengthSqEpsilon) continue;
        en = en * (1.0f / cyskalyr::sqrt(lenSq));
        if (cyskalyr::dot(en, centroid - p0) > 0.0f) en = -en;
        const float off = cyskalyr::dot(en, p0);
        const float f0 = cyskalyr::dot(en, c0) - off;
        const float f1 = cyskalyr::dot(en, c1) - off;
        if (f0 > 0.0f && f1 > 0.0f) {
            return false;
        }
        if (f0 > 0.0f) {
            const float t = f0 / (f0 - f1);
            if (t > t0) { t0 = t; id0 = clipEnterId(static_cast<uint32_t>(e)); }
        } else if (f1 > 0.0f) {
            const float t = f0 / (f0 - f1);
            if (t < t1) { t1 = t; id1 = clipExitId(static_cast<uint32_t>(e)); }
        }
    }
    if (t0 > t1) {
        return false;
    }

    ContactManifold m{};
    m.normal = capsuleIsA ? -faceN : faceN;
    const uint32_t faces = fold6(faceId);
    const float ts[2] = {t0, t1};
    const uint32_t ids[2] = {id0, id1};
    for (int k = 0; k < 2; ++k) {
        const cyskalyr::Vec3 core = c0 + seg * ts[k];
        const float planeDist = cyskalyr::dot(faceN, core) - faceOff;
        const float sep = planeDist - cap.radius();
        if (sep > specDist) continue;
        const cyskalyr::Vec3 onCapsule = core - faceN * cap.radius();
        const cyskalyr::Vec3 onPoly = core - faceN * planeDist;
        if (capsuleIsA) {
            pushPoint(m, onCapsule, onPoly, sep, makeFeature(kFeatCapsuleFace, faces, ids[k]));
        } else {
            pushPoint(m, onPoly, onCapsule, sep, makeFeature(kFeatCapsuleFace, faces, ids[k]));
        }
    }
    if (m.pointCount == 0) {
        return false;
    }
    out = m;
    return true;
}

bool collideConvexGeneral(
    const ConvexView& A,
    const ConvexView& B,
    float specDist,
    bool preferB,
    ContactManifold& out) noexcept {
    ConvexDistanceResult dr{};
    if (!convexSignedDistance(A.core(), B.core(), specDist, dr)) {
        return false;
    }
    if (dr.separation > specDist) {
        return false;
    }
    const cyskalyr::Vec3 n = dr.normal;

    if (A.isPolytope() && B.isPolytope()) {
        if (buildPolytopeManifold(A, B, n, specDist, preferB, out)) {
            return true;
        }
    } else if (A.isCapsule() && B.isPolytope()) {
        if (buildCapsuleFaceManifold(A, B, true, n, specDist, out)) {
            return true;
        }
    } else if (B.isCapsule() && A.isPolytope()) {
        if (buildCapsuleFaceManifold(B, A, false, n, specDist, out)) {
            return true;
        }
    }

    out.pointCount = 0;
    out.normal = n;
    pushPoint(out, dr.pointA, dr.pointB, dr.separation, makeFeature(kFeatGjkPoint, 0, 0));

    // Cylinders have flat caps but no polygonal faces: sample perturbed support pairs for a stable patch.
    if (A.isCylinder() || B.isCylinder()) {
        const GjkConvex fa = A.full();
        const GjkConvex fb = B.full();
        const cyskalyr::OrthonormalBasis basis = cyskalyr::stableOrthonormalBasis(n);
        const cyskalyr::Vec3 t1 = basis.tangent;
        const cyskalyr::Vec3 t2 = basis.bitangent;
        const float eps = 0.04f;
        const cyskalyr::Vec3 pertDirs[4] = {
            cyskalyr::normalizeOr(n + t1 * eps, cyskalyr::Vec3::zero(), 1e-6f),
            cyskalyr::normalizeOr(n - t1 * eps, cyskalyr::Vec3::zero(), 1e-6f),
            cyskalyr::normalizeOr(n + t2 * eps, cyskalyr::Vec3::zero(), 1e-6f),
            cyskalyr::normalizeOr(n - t2 * eps, cyskalyr::Vec3::zero(), 1e-6f),
        };
        const float depth = (cyskalyr::max)(0.0f, -dr.separation);
        for (int k = 0; k < 4; ++k) {
            const cyskalyr::Vec3 pA = fa.support(pertDirs[k]);
            const cyskalyr::Vec3 pB = fb.support(-pertDirs[k]);
            const float sep = cyskalyr::dot(pB - pA, n);
            if (sep <= specDist && sep >= -depth - 5.0f) { // cm
                pushPoint(out, pA, pA + n * sep, sep, makeFeature(kFeatSampled, 0, static_cast<uint32_t>(k)));
            }
        }
    }
    return true;
}

bool collideConvexPair(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const ShapeType tA = shapeA.type();
    const ShapeType tB = shapeB.type();

    if (tA == ShapeType::Sphere && tB == ShapeType::Sphere) {
        return collideSphereSphere(static_cast<const SphereShape&>(shapeA), tfA,
                                   static_cast<const SphereShape&>(shapeB), tfB, specDist, out);
    }
    if (tA == ShapeType::Sphere && tB == ShapeType::Box) {
        return collideSphereBox(static_cast<const SphereShape&>(shapeA), tfA,
                                static_cast<const BoxShape&>(shapeB), tfB, specDist, out);
    }
    if (tA == ShapeType::Box && tB == ShapeType::Sphere) {
        if (collideSphereBox(static_cast<const SphereShape&>(shapeB), tfB,
                             static_cast<const BoxShape&>(shapeA), tfA, specDist, out)) {
            flipManifold(out);
            return true;
        }
        return false;
    }
    if (tA == ShapeType::Sphere && tB == ShapeType::Capsule) {
        return collideSphereCapsule(static_cast<const SphereShape&>(shapeA), tfA,
                                    static_cast<const CapsuleShape&>(shapeB), tfB, specDist, out);
    }
    if (tA == ShapeType::Capsule && tB == ShapeType::Sphere) {
        if (collideSphereCapsule(static_cast<const SphereShape&>(shapeB), tfB,
                                 static_cast<const CapsuleShape&>(shapeA), tfA, specDist, out)) {
            flipManifold(out);
            return true;
        }
        return false;
    }
    if (tA == ShapeType::Capsule && tB == ShapeType::Capsule) {
        return collideCapsuleCapsule(static_cast<const CapsuleShape&>(shapeA), tfA,
                                     static_cast<const CapsuleShape&>(shapeB), tfB, specDist, out);
    }
    if (tA == ShapeType::Box && tB == ShapeType::Box) {
        return collideBoxBox(static_cast<const BoxShape&>(shapeA), tfA,
                             static_cast<const BoxShape&>(shapeB), tfB, specDist, out);
    }
    ConvexView va{};
    va.shape = &shapeA;
    va.tf = tfA;
    ConvexView vb{};
    vb.shape = &shapeB;
    vb.tf = tfB;
    return collideConvexGeneral(va, vb, specDist, false, out);
}

// ============================================================================
// Convex vs triangle (meshes / heightfields). Triangle vertices are in the pair frame; the convex is A.
// ============================================================================

// Dedicated SAT box-triangle (computed in the box frame) with face clipping.
bool collideBoxTriangle(
    const BoxShape& box,
    const cyskalyr::RigidTransform& tfBox,
    const cyskalyr::Vec3 w[3],
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3 e = box.halfExtents();
    const cyskalyr::Vec3 t[3] = {
        cyskalyr::inverseTransformPoint(tfBox, w[0]),
        cyskalyr::inverseTransformPoint(tfBox, w[1]),
        cyskalyr::inverseTransformPoint(tfBox, w[2]),
    };
    cyskalyr::Vec3 triN = cyskalyr::cross(t[1] - t[0], t[2] - t[0]);
    const float triNLenSq = cyskalyr::lengthSquared(triN);
    if (triNLenSq <= 1e-4f) { // cm^4
        return false;
    }
    triN = triN * (1.0f / cyskalyr::sqrt(triNLenSq));
    auto radiusOn = [&](const cyskalyr::Vec3& ax) noexcept {
        return e.x * cyskalyr::abs(ax.x) + e.y * cyskalyr::abs(ax.y) + e.z * cyskalyr::abs(ax.z);
    };

    // Axis 0: triangle normal, oriented from the box toward the triangle.
    int bestType = 0;
    int bestIdx = 0;
    cyskalyr::Vec3 bestAxis{};
    float best = 0.0f;
    {
        const float d = cyskalyr::dot(triN, t[0]);
        bestAxis = (d >= 0.0f) ? triN : -triN;
        best = cyskalyr::abs(d) - radiusOn(triN);
        if (best > specDist) return false;
    }
    // Axes 1..3: box faces.
    for (int i = 0; i < 3; ++i) {
        const float mn = (cyskalyr::min)(t[0][i], (cyskalyr::min)(t[1][i], t[2][i]));
        const float mx = (cyskalyr::max)(t[0][i], (cyskalyr::max)(t[1][i], t[2][i]));
        const float sepPos = mn - e[i];
        const float sepNeg = -e[i] - mx;
        const float sep = (cyskalyr::max)(sepPos, sepNeg);
        if (sep > specDist) return false;
        if (sep > best + 1e-1f) { // cm
            best = sep;
            bestType = 1;
            bestIdx = i;
            bestAxis = cyskalyr::Vec3::zero();
            bestAxis[i] = (sepPos >= sepNeg) ? 1.0f : -1.0f;
        }
    }
    // Axes 4..12: edge cross products.
    const float bestFaceSep = best;
    for (int i = 0; i < 3; ++i) {
        cyskalyr::Vec3 bAx = cyskalyr::Vec3::zero();
        bAx[i] = 1.0f;
        for (int k = 0; k < 3; ++k) {
            const cyskalyr::Vec3 edge = t[(k + 1) % 3] - t[k];
            cyskalyr::Vec3 ax = cyskalyr::cross(bAx, edge);
            const float lenSq = cyskalyr::lengthSquared(ax);
            if (lenSq <= 1e-6f * cyskalyr::lengthSquared(edge)) continue;
            ax = ax * (1.0f / cyskalyr::sqrt(lenSq));
            const float r = radiusOn(ax);
            const float p0 = cyskalyr::dot(ax, t[0]);
            const float p1 = cyskalyr::dot(ax, t[1]);
            const float p2 = cyskalyr::dot(ax, t[2]);
            const float mn = (cyskalyr::min)(p0, (cyskalyr::min)(p1, p2));
            const float mx = (cyskalyr::max)(p0, (cyskalyr::max)(p1, p2));
            const float sepPos = mn - r;
            const float sepNeg = -r - mx;
            const float sep = (cyskalyr::max)(sepPos, sepNeg);
            if (sep > specDist) return false;
            if (sep > best && sep > bestFaceSep + 0.5f) { // cm
                best = sep;
                bestType = 2;
                bestIdx = i * 3 + k;
                bestAxis = (sepPos >= sepNeg) ? ax : -ax;
            }
        }
    }

    ContactManifold m{};
    m.normal = cyskalyr::normalizeOr(cyskalyr::transformDirection(tfBox, bestAxis), cyskalyr::Vec3::unitZ(), 1e-6f);
    const uint32_t triSide = (cyskalyr::dot(triN, bestAxis) <= 0.0f) ? 0u : 1u;

    if (bestType == 2) {
        const int i = bestIdx / 3;
        const int k = bestIdx % 3;
        cyskalyr::Vec3 corner = cyskalyr::Vec3::zero();
        for (int a = 0; a < 3; ++a) {
            if (a == i) continue;
            corner[a] = (bestAxis[a] >= 0.0f) ? e[a] : -e[a];
        }
        cyskalyr::Vec3 half = cyskalyr::Vec3::zero();
        half[i] = e[i];
        cyskalyr::Vec3 cA, cB;
        closestPointsOnSegments(corner - half, corner + half, t[k], t[(k + 1) % 3], cA, cB);
        const float sep = cyskalyr::dot(cB - cA, bestAxis);
        pushPoint(m, cyskalyr::transformPoint(tfBox, cA), cyskalyr::transformPoint(tfBox, cB), sep,
                  makeFeature(kFeatEdge, 0, static_cast<uint32_t>(bestIdx)));
        out = m;
        return true;
    }

    ClipVert bufA[kMaxClipVerts];
    ClipVert bufB[kMaxClipVerts];
    const ClipVert* res = nullptr;
    int resCnt = 0;

    if (bestType == 0) {
        // Reference = triangle face (outward toward the box = -bestAxis); incident = box face toward triangle.
        const cyskalyr::Vec3 refN = -bestAxis;
        ClipVert boxFace[4];
        cyskalyr::Vec3 faceN{};
        float faceOff = 0.0f;
        uint32_t faceId = 0;
        (void)boxFacePolygon(e, cyskalyr::RigidTransform::identity(), bestAxis, boxFace, faceN, faceOff, faceId);
        const ClipVert triPoly[3] = {{t[0], clipVertexId(0)}, {t[1], clipVertexId(1)}, {t[2], clipVertexId(2)}};
        resCnt = clipAgainstReference(triPoly, 3, refN, boxFace, 4, bufA, bufB, &res);
        const float refOff = cyskalyr::dot(refN, t[0]);
        const uint32_t faces = (triSide << 6) | faceId;
        for (int r = 0; r < resCnt; ++r) {
            const float sep = cyskalyr::dot(refN, res[r].p) - refOff;
            if (sep > specDist) continue;
            pushPoint(m, cyskalyr::transformPoint(tfBox, res[r].p), cyskalyr::transformPoint(tfBox, res[r].p - refN * sep), sep,
                      makeFeature(kFeatPolyRefB, faces, res[r].id));
        }
    } else {
        // Reference = box face (outward = bestAxis); incident = the triangle.
        ClipVert boxFace[4];
        cyskalyr::Vec3 faceN{};
        float faceOff = 0.0f;
        uint32_t faceId = 0;
        (void)boxFacePolygon(e, cyskalyr::RigidTransform::identity(), bestAxis, boxFace, faceN, faceOff, faceId);
        const ClipVert triPoly[3] = {{t[0], clipVertexId(0)}, {t[1], clipVertexId(1)}, {t[2], clipVertexId(2)}};
        resCnt = clipAgainstReference(boxFace, 4, faceN, triPoly, 3, bufA, bufB, &res);
        const uint32_t faces = (faceId << 6) | triSide;
        for (int r = 0; r < resCnt; ++r) {
            const float sep = cyskalyr::dot(faceN, res[r].p) - faceOff;
            if (sep > specDist) continue;
            pushPoint(m, cyskalyr::transformPoint(tfBox, res[r].p - faceN * sep), cyskalyr::transformPoint(tfBox, res[r].p), sep,
                      makeFeature(kFeatPolyRefA, faces, res[r].id));
        }
    }
    if (m.pointCount == 0) {
        return false;
    }
    out = m;
    return true;
}

// Dedicated capsule-triangle: exact segment/triangle closest points, 2-point patch when lying flat.
// Returns 1 = contact, 0 = no contact, -1 = deep (core segment crosses the triangle): use GJK/EPA.
int collideCapsuleTriangle(
    const CapsuleShape& cap,
    const cyskalyr::RigidTransform& tfC,
    const cyskalyr::Vec3 w[3],
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3 p0 = cyskalyr::transformPoint(tfC, {0.0f, 0.0f, -cap.halfHeight()});
    const cyskalyr::Vec3 p1 = cyskalyr::transformPoint(tfC, {0.0f, 0.0f, cap.halfHeight()});
    const float r = cap.radius();
    cyskalyr::Vec3 triN = cyskalyr::cross(w[1] - w[0], w[2] - w[0]);
    const float lenSq = cyskalyr::lengthSquared(triN);
    if (lenSq <= 1e-4f) { // cm^4
        return 0;
    }
    triN = triN * (1.0f / cyskalyr::sqrt(lenSq));

    const float dA = cyskalyr::dot(p0 - w[0], triN);
    const float dB = cyskalyr::dot(p1 - w[0], triN);
    if (dA * dB < 0.0f) {
        const cyskalyr::Vec3 x = p0 + (p1 - p0) * (dA / (dA - dB));
        uint8_t fm = 0;
        const cyskalyr::Vec3 q = closestPointOnTriangle(x, w[0], w[1], w[2], fm);
        if (fm == 0u || cyskalyr::lengthSquared(q - x) <= kLengthSqEpsilon) {
            return -1;
        }
    }

    float bestSq = std::numeric_limits<float>::max();
    cyskalyr::Vec3 cs{}, ct{};
    for (const cyskalyr::Vec3& p : {p0, p1}) {
        uint8_t fm = 0;
        const cyskalyr::Vec3 q = closestPointOnTriangle(p, w[0], w[1], w[2], fm);
        const float d2 = cyskalyr::lengthSquared(q - p);
        if (d2 < bestSq) { bestSq = d2; cs = p; ct = q; }
    }
    for (int k = 0; k < 3; ++k) {
        cyskalyr::Vec3 c1, c2;
        closestPointsOnSegments(p0, p1, w[k], w[(k + 1) % 3], c1, c2);
        const float d2 = cyskalyr::lengthSquared(c2 - c1);
        if (d2 < bestSq) { bestSq = d2; cs = c1; ct = c2; }
    }
    const float maxD = r + specDist;
    if (bestSq > maxD * maxD) {
        return 0;
    }
    const float dist = cyskalyr::sqrt(bestSq);
    if (dist <= 1e-3f) { // cm
        return -1;
    }
    const cyskalyr::Vec3 n = (ct - cs) * (1.0f / dist); // A (capsule) -> B (triangle)

    ContactManifold m{};
    const cyskalyr::Vec3 seg = p1 - p0;
    const float segLenSq = cyskalyr::lengthSquared(seg);
    const cyskalyr::Vec3 refN = (cyskalyr::dot(triN, cs - w[0]) >= 0.0f) ? triN : -triN; // triangle side facing the capsule
    if (segLenSq > 1e-4f && cyskalyr::abs(cyskalyr::dot(seg, refN)) < 0.3f * cyskalyr::sqrt(segLenSq) && cyskalyr::dot(-n, refN) > 0.95f) {
        const cyskalyr::Vec3 centroid = (w[0] + w[1] + w[2]) * (1.0f / 3.0f);
        float t0 = 0.0f;
        float t1 = 1.0f;
        uint32_t id0 = clipVertexId(0);
        uint32_t id1 = clipVertexId(1);
        bool empty = false;
        for (int k = 0; k < 3 && !empty; ++k) {
            cyskalyr::Vec3 en = cyskalyr::cross(w[(k + 1) % 3] - w[k], refN);
            const float enLenSq = cyskalyr::lengthSquared(en);
            if (enLenSq <= kLengthSqEpsilon) continue;
            en = en * (1.0f / cyskalyr::sqrt(enLenSq));
            if (cyskalyr::dot(en, centroid - w[k]) > 0.0f) en = -en;
            const float off = cyskalyr::dot(en, w[k]);
            const float f0 = cyskalyr::dot(en, p0) - off;
            const float f1 = cyskalyr::dot(en, p1) - off;
            if (f0 > 0.0f && f1 > 0.0f) {
                empty = true;
            } else if (f0 > 0.0f) {
                const float tt = f0 / (f0 - f1);
                if (tt > t0) { t0 = tt; id0 = clipEnterId(static_cast<uint32_t>(k)); }
            } else if (f1 > 0.0f) {
                const float tt = f0 / (f0 - f1);
                if (tt < t1) { t1 = tt; id1 = clipExitId(static_cast<uint32_t>(k)); }
            }
        }
        if (!empty && t0 <= t1) {
            const float ts[2] = {t0, t1};
            const uint32_t ids[2] = {id0, id1};
            const uint32_t faces = (cyskalyr::dot(refN, triN) > 0.0f) ? 0u : 1u;
            m.normal = -refN;
            for (int k = 0; k < 2; ++k) {
                const cyskalyr::Vec3 core = p0 + seg * ts[k];
                const float planeDist = cyskalyr::dot(refN, core - w[0]);
                const float sep = planeDist - r;
                if (sep > specDist) continue;
                pushPoint(m, core - refN * r, core - refN * planeDist, sep, makeFeature(kFeatCapsuleFace, faces, ids[k]));
            }
        }
    }
    if (m.pointCount == 0) {
        m.normal = n;
        pushPoint(m, cs + n * r, ct, dist - r, makeFeature(kFeatGjkPoint, 0, 0));
    }
    out = m;
    return 1;
}

bool collideConvexTriangle(
    const Shape& convex,
    const cyskalyr::RigidTransform& tfC,
    const cyskalyr::Vec3 w[3],
    uint8_t activeEdges,
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3& w0 = w[0];
    const cyskalyr::Vec3& w1 = w[1];
    const cyskalyr::Vec3& w2 = w[2];
    const cyskalyr::Vec3 triNormal = cyskalyr::normalizeOr(cyskalyr::cross(w1 - w0, w2 - w0), cyskalyr::Vec3::zero(), 1e-6f);
    if (cyskalyr::lengthSquared(triNormal) <= 1e-12f) {
        return false;
    }

    // Exact analytical path for Sphere vs Triangle with anti-ghost active-edge filtering.
    if (convex.type() == ShapeType::Sphere) {
        const auto& sph = static_cast<const SphereShape&>(convex);
        uint8_t featureMask = 0;
        const cyskalyr::Vec3 closest = closestPointOnTriangle(tfC.translation, w0, w1, w2, featureMask);
        const cyskalyr::Vec3 delta = tfC.translation - closest;
        const float distSq = cyskalyr::lengthSquared(delta);
        const float maxD = sph.radius() + specDist;
        if (distSq > maxD * maxD) {
            return false;
        }
        const float dist = cyskalyr::sqrt(distSq);
        cyskalyr::Vec3 pushNormalFromTri = (dist > kLengthEpsilon) ? (delta * (1.0f / dist)) : triNormal;
        float sep = dist - sph.radius();
        cyskalyr::Vec3 pointB = closest;

        // Anti-ghost: touching an inactive internal edge (or a vertex whose edges are all inactive) on the
        // front side snaps the normal to the face normal. Whenever the normal is snapped the separation is
        // the signed plane distance minus the radius (never the feature distance, which underestimates it).
        const bool isGhostFeature = (featureMask != 0) && ((featureMask & activeEdges) == 0);
        const float signedPlaneDist = cyskalyr::dot(tfC.translation - w0, triNormal);
        if (isGhostFeature && signedPlaneDist >= -sph.radius() * 0.5f) {
            pushNormalFromTri = triNormal;
            sep = signedPlaneDist - sph.radius();
            pointB = tfC.translation - triNormal * signedPlaneDist;
            if (sep > specDist) return false;
        } else if (cyskalyr::dot(pushNormalFromTri, triNormal) < 0.0f && signedPlaneDist > -5.0f) { // cm
            pushNormalFromTri = triNormal;
            sep = signedPlaneDist - sph.radius();
            pointB = tfC.translation - triNormal * signedPlaneDist;
        }

        out.normal = -pushNormalFromTri; // A (convex) -> B (triangle)
        pushPoint(out, tfC.translation + out.normal * sph.radius(), pointB, sep, makeFeature(kFeatSphereTri, 0, 0));
        return true;
    }

    ContactManifold m{};
    bool ok = false;
    if (convex.type() == ShapeType::Box) {
        ok = collideBoxTriangle(static_cast<const BoxShape&>(convex), tfC, w, specDist, m);
    } else {
        int res = -1;
        if (convex.type() == ShapeType::Capsule) {
            res = collideCapsuleTriangle(static_cast<const CapsuleShape&>(convex), tfC, w, specDist, m);
        }
        if (res < 0) {
            ConvexView va{};
            va.shape = &convex;
            va.tf = tfC;
            ConvexView vb{};
            vb.tri = w;
            ok = collideConvexGeneral(va, vb, specDist, true, m);
        } else {
            ok = (res == 1);
        }
    }
    if (!ok || m.pointCount == 0) {
        return false;
    }

    // Anti-ghost: if the normal deviates from the face normal, the convex centre is on the front side and the
    // contact lies near an inactive edge, snap the normal to the face and recompute plane separations.
    const float centerPlaneDist = cyskalyr::dot(tfC.translation - w0, triNormal);
    if (centerPlaneDist > 0.0f && activeEdges != 0x7u) {
        const float align = cyskalyr::dot(-m.normal, triNormal);
        if (align < 0.995f) {
            uint8_t fMask = 0;
            (void)closestPointOnTriangle(m.points[0].worldPointB, w0, w1, w2, fMask);
            const cyskalyr::Vec3 pB = m.points[0].worldPointB;
            const cyskalyr::Vec3 edgesStart[3] = {w0, w1, w2};
            const cyskalyr::Vec3 edgesEnd[3] = {w1, w2, w0};
            bool nearInactive = (fMask != 0 && (fMask & activeEdges) == 0);
            for (int e = 0; e < 3 && !nearInactive; ++e) {
                if ((activeEdges & (1u << e)) != 0) continue;
                const cyskalyr::Vec3 ab = edgesEnd[e] - edgesStart[e];
                const float abSq = cyskalyr::lengthSquared(ab);
                if (abSq <= kLengthSqEpsilon) continue;
                const float t = cyskalyr::clamp(cyskalyr::dot(pB - edgesStart[e], ab) / abSq, 0.0f, 1.0f);
                const cyskalyr::Vec3 q = edgesStart[e] + ab * t;
                if (cyskalyr::lengthSquared(pB - q) < 2.0f * 2.0f) { // cm
                    nearInactive = true;
                }
            }
            if (nearInactive) {
                const cyskalyr::Vec3 deepestA = cyskalyr::transformPoint(tfC, convex.support(cyskalyr::inverseTransformDirection(tfC, -triNormal)));
                const float planeSep = cyskalyr::dot(deepestA - w0, triNormal);
                if (planeSep > specDist) {
                    return false;
                }
                m.normal = -triNormal;
                for (uint8_t i = 0; i < m.pointCount; ++i) {
                    m.points[i].separation = cyskalyr::dot(m.points[i].worldPointA - w0, triNormal);
                    m.points[i].worldPointB = m.points[i].worldPointA - triNormal * m.points[i].separation;
                }
            }
        }
    }
    out = m;
    return true;
}

// ============================================================================
// Recursive dispatch
// ============================================================================

// Per-triangle manifolds of one convex against one mesh / heightfield are merged when their normals agree:
// a box resting across several coplanar triangles yields ONE 4-point manifold (deepest + widest points kept
// by addPoint, duplicated points on shared edges fused) instead of one manifold per triangle.
void mergeOrAppend(std::vector<ContactManifold>& out, size_t start, const ContactManifold& m) {
    constexpr float kMergeCos = 0.999f;
    for (size_t i = start; i < out.size(); ++i) {
        ContactManifold& e = out[i];
        if (cyskalyr::dot(e.normal, m.normal) >= kMergeCos) {
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                e.addPoint(m.points[p]);
            }
            return;
        }
    }
    out.push_back(m);
}

void collideRecursive(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    uint32_t ctx,
    std::vector<ContactManifold>& outManifolds) {
    // 1. Compound decomposition. Children are culled by AABB first; contact local points are converted back
    //    to the BODY frame after the recursion (the solver rotates them with the body rotation), and the child
    //    index is mixed into the feature ids so sibling children never share a warm-start slot.
    if (shapeA.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(shapeA);
        const cyskalyr::Aabb otherInA = cyskalyr::inflated(cyskalyr::transformed(cyskalyr::relativeTo(tfB, tfA), shapeB.localBounds()), specDist);
        const auto& children = comp.children();
        for (size_t i = 0; i < children.size(); ++i) {
            const auto& sub = children[i];
            if (!sub.shape || !cyskalyr::overlaps(comp.childBounds(i), otherInA)) continue;
            const size_t start = outManifolds.size();
            collideRecursive(*sub.shape, childPose(tfA, sub.localTransform), shapeB, tfB, specDist,
                             mixContext(ctx, static_cast<uint32_t>(i) + 1u), outManifolds);
            for (size_t m = start; m < outManifolds.size(); ++m) {
                auto& man = outManifolds[m];
                for (uint8_t p = 0; p < man.pointCount; ++p) {
                    man.points[p].localPointA = cyskalyr::inverseTransformPoint(tfA, man.points[p].worldPointA);
                }
            }
        }
        return;
    }
    if (shapeB.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(shapeB);
        const cyskalyr::Aabb otherInB = cyskalyr::inflated(cyskalyr::transformed(cyskalyr::relativeTo(tfA, tfB), shapeA.localBounds()), specDist);
        const auto& children = comp.children();
        for (size_t i = 0; i < children.size(); ++i) {
            const auto& sub = children[i];
            if (!sub.shape || !cyskalyr::overlaps(comp.childBounds(i), otherInB)) continue;
            const size_t start = outManifolds.size();
            collideRecursive(shapeA, tfA, *sub.shape, childPose(tfB, sub.localTransform), specDist,
                             mixContext(ctx, (static_cast<uint32_t>(i) + 1u) | 0x80000000u), outManifolds);
            for (size_t m = start; m < outManifolds.size(); ++m) {
                auto& man = outManifolds[m];
                for (uint8_t p = 0; p < man.pointCount; ++p) {
                    man.points[p].localPointB = cyskalyr::inverseTransformPoint(tfB, man.points[p].worldPointB);
                }
            }
        }
        return;
    }

    // 2. Convex vs Convex
    if (shapeA.isConvex() && shapeB.isConvex()) {
        ContactManifold m{};
        if (collideConvexPair(shapeA, tfA, shapeB, tfB, specDist, m)) {
            finalizeLocalPoints(m, tfA, tfB);
            applyContext(m, ctx);
            outManifolds.push_back(m);
        }
        return;
    }

    // 3. Convex vs TriangleMesh (triangles processed in deterministic BVH traversal order, no scratch list)
    if (shapeA.isConvex() && shapeB.type() == ShapeType::TriangleMesh) {
        const auto& mesh = static_cast<const TriangleMeshShape&>(shapeB);
        const cyskalyr::RigidTransform aInMesh = cyskalyr::relativeTo(tfA, tfB);
        const cyskalyr::Aabb qBox = cyskalyr::inflated(cyskalyr::transformed(aInMesh, shapeA.localBounds()), specDist);
        const auto& verts = mesh.vertices();
        const auto& tris = mesh.triangles();
        const size_t meshStart = outManifolds.size();
        mesh.queryAabbLocal(qBox, [&](uint32_t ti) {
            const MeshTriangle& tri = tris[ti];
            const cyskalyr::Vec3 w[3] = {
                cyskalyr::transformPoint(tfB, verts[tri.i0]),
                cyskalyr::transformPoint(tfB, verts[tri.i1]),
                cyskalyr::transformPoint(tfB, verts[tri.i2]),
            };
            ContactManifold m{};
            if (collideConvexTriangle(shapeA, tfA, w, tri.activeEdges, specDist, m)) {
                finalizeLocalPoints(m, tfA, tfB);
                applyContext(m, mixContext(ctx, ti ^ 0x5BD1E995u));
                mergeOrAppend(outManifolds, meshStart, m);
            }
        });
        return;
    }
    if (shapeA.type() == ShapeType::TriangleMesh && shapeB.isConvex()) {
        const size_t before = outManifolds.size();
        collideRecursive(shapeB, tfB, shapeA, tfA, specDist, ctx, outManifolds);
        for (size_t i = before; i < outManifolds.size(); ++i) {
            flipManifold(outManifolds[i]);
        }
        return;
    }

    // 4. Convex vs HeightField (active edges computed from the dihedral angles; borders stay active)
    if (shapeA.isConvex() && shapeB.type() == ShapeType::HeightField) {
        const auto& hf = static_cast<const HeightFieldShape&>(shapeB);
        const cyskalyr::RigidTransform aInHf = cyskalyr::relativeTo(tfA, tfB);
        const cyskalyr::Aabb qBox = cyskalyr::inflated(cyskalyr::transformed(aInHf, shapeA.localBounds()), specDist);
        const size_t hfStart = outManifolds.size();
        hf.queryTrianglesLocal(qBox, [&](const HeightFieldTriangle& ht) {
            const cyskalyr::Vec3 w[3] = {
                cyskalyr::transformPoint(tfB, ht.v[0]),
                cyskalyr::transformPoint(tfB, ht.v[1]),
                cyskalyr::transformPoint(tfB, ht.v[2]),
            };
            ContactManifold m{};
            if (collideConvexTriangle(shapeA, tfA, w, ht.activeEdges, specDist, m)) {
                finalizeLocalPoints(m, tfA, tfB);
                applyContext(m, mixContext(ctx, ht.triId ^ 0x5BD1E995u));
                mergeOrAppend(outManifolds, hfStart, m);
            }
        });
        return;
    }
    if (shapeA.type() == ShapeType::HeightField && shapeB.isConvex()) {
        const size_t before = outManifolds.size();
        collideRecursive(shapeB, tfB, shapeA, tfA, specDist, ctx, outManifolds);
        for (size_t i = before; i < outManifolds.size(); ++i) {
            flipManifold(outManifolds[i]);
        }
        return;
    }
}

// Guarantees featureIds are unique across all manifolds produced for one body pair (warm-start key).
// Duplicates are renamed deterministically (output order is deterministic), with no heap allocation.
void makeFeatureIdsUnique(std::vector<ContactManifold>& manifolds, size_t start) noexcept {
    const size_t end = manifolds.size();
    if (end - start <= 1) {
        return; // ids are unique within a single manifold by construction
    }
    size_t total = 0;
    for (size_t m = start; m < end; ++m) {
        total += manifolds[m].pointCount;
    }
    constexpr size_t kTableSize = 1024; // power of two, load factor <= 0.5
    if (total <= kTableSize / 2) {
        uint32_t keys[kTableSize];
        uint8_t used[kTableSize];
        std::memset(used, 0, sizeof(used));
        auto contains = [&](uint32_t id) noexcept {
            size_t h = mix32(id) & (kTableSize - 1);
            while (used[h]) {
                if (keys[h] == id) return true;
                h = (h + 1) & (kTableSize - 1);
            }
            return false;
        };
        auto insert = [&](uint32_t id) noexcept {
            size_t h = mix32(id) & (kTableSize - 1);
            while (used[h]) h = (h + 1) & (kTableSize - 1);
            used[h] = 1;
            keys[h] = id;
        };
        for (size_t m = start; m < end; ++m) {
            auto& man = manifolds[m];
            for (uint8_t p = 0; p < man.pointCount; ++p) {
                uint32_t id = man.points[p].featureId;
                while (contains(id)) {
                    id = mix32(id + 0x9E3779B9u);
                }
                insert(id);
                man.points[p].featureId = id;
            }
        }
        return;
    }
    // Rare huge pairs: quadratic but allocation-free.
    for (size_t m = start; m < end; ++m) {
        auto& man = manifolds[m];
        for (uint8_t p = 0; p < man.pointCount; ++p) {
            uint32_t id = man.points[p].featureId;
            for (;;) {
                bool clash = false;
                for (size_t m2 = start; m2 <= m && !clash; ++m2) {
                    const auto& o = manifolds[m2];
                    const uint8_t lim = (m2 == m) ? p : o.pointCount;
                    for (uint8_t q = 0; q < lim; ++q) {
                        if (o.points[q].featureId == id) {
                            clash = true;
                            break;
                        }
                    }
                }
                if (!clash) break;
                id = mix32(id + 0x9E3779B9u);
            }
            man.points[p].featureId = id;
        }
    }
}

} // namespace

void collideShapes(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    std::vector<ContactManifold>& outManifolds) {
    const size_t start = outManifolds.size();
    collideRecursive(shapeA, tfA, shapeB, tfB, specDist, 0u, outManifolds);
    makeFeatureIdsUnique(outManifolds, start);
}

void collideShapes(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    std::vector<ContactManifold>& outManifolds,
    uint8_t& separatingAxisCache) {
    const bool boxes = shapeA.type() == ShapeType::Box && shapeB.type() == ShapeType::Box;
    if (!boxes) {
        collideShapes(shapeA, tfA, shapeB, tfB, specDist, outManifolds);
        return;
    }
    const auto& boxA = static_cast<const BoxShape&>(shapeA);
    const auto& boxB = static_cast<const BoxShape&>(shapeB);
    // collideBoxBox rejects the pair as soon as one axis separates it by more than specDist, whatever the axis:
    // the axis that did last time usually still does (Gregorius' SAT cache), and testing it first gives the same
    // answer as the full test.
    const uint8_t cached = separatingAxisCache;
    if (cached >= 1u && cached <= 15u && boxBoxAxisSeparation(boxA, tfA, boxB, tfB, cached - 1) > specDist) {
        return;
    }
    const size_t start = outManifolds.size();
    collideShapes(shapeA, tfA, shapeB, tfB, specDist, outManifolds);
    uint8_t axis = 0;
    if (outManifolds.size() == start) {
        for (int k = 0; k < 15; ++k) {
            if (boxBoxAxisSeparation(boxA, tfA, boxB, tfB, k) > specDist) {
                axis = static_cast<uint8_t>(k + 1);
                break;
            }
        }
    }
    separatingAxisCache = axis;
}

} // namespace cyphys
