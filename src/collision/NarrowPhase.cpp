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
#include <cstddef>
#include <cstring>
#include <limits>
#include <new>
#include <type_traits>
#include <vector>
#include <cyskalyr/simd/Float4.h>
#include "collision/CompoundFrames.h"
#include "core/FpMode.h"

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
    ConvexDistanceResult& out,
    cyskalyr::Vec3* separatingDirection) noexcept {
    const float radii = a.radius + b.radius;
    const GjkResult g = gjkDistance(a, b, (maxDistance >= 0.0f) ? maxDistance + radii : -1.0f);
    if (!g.intersecting) {
        if (separatingDirection != nullptr) *separatingDirection = g.normal;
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
        cyskalyr::Vec3 n = fpm::normalizeOr(fb.center() - fa.center(), cyskalyr::Vec3::unitZ(), 1e-6f);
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
    // 11 was the sampled points of cylinders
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

    const cyskalyr::Vec3 worldNormal = fpm::normalizeOr(cyskalyr::transformDirection(tfB, localNormal), cyskalyr::Vec3::unitZ(), 1e-6f);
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

// Two capsules side by side touch along a line: one point at each end of it, without which a log laid on two others
// rocks for ever. So do cylinders, and the edges of polytopes (as a line without radius). The line is the stretch where the axes face each other, cut where their angle has opened the gap by
// kCapsuleLineGap: it shrinks as the capsules turn across each other, down to the single closest point. The points
// keep the distance along the normal, so an end that is still up is known before it lands.
constexpr float kCapsuleLineGap = 0.05f; // cm

bool pushCapsuleLine(
    const cyskalyr::Vec3 (&axisA)[2], float radiusA,
    const cyskalyr::Vec3 (&axisB)[2], float radiusB,
    const cyskalyr::Vec3& closestOnA, const cyskalyr::Vec3& n, float dist, float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3 alongA = axisA[1] - axisA[0];
    const cyskalyr::Vec3 alongB = axisB[1] - axisB[0];
    const float lengthA = cyskalyr::length(alongA);
    const float lengthB = cyskalyr::length(alongB);
    if (dist <= kLengthEpsilon || lengthA <= kLengthEpsilon || lengthB <= kLengthEpsilon) {
        return false;
    }
    const cyskalyr::Vec3 u = alongA * (1.0f / lengthA);
    const cyskalyr::Vec3 v = alongB * (1.0f / lengthB);
    const float cosine = cyskalyr::dot(u, v);
    if (cyskalyr::abs(cosine) < 0.9f) {
        return false; // the line would be a few centimetres at most
    }
    // Per centimetre along A, how far the point of B that faces it moves sideways: x cm away from the closest
    // points, that opens the gap by (drift x)^2 / (2 dist).
    const cyskalyr::Vec3 step = v * cosine - u;
    const cyskalyr::Vec3 drift = step - n * cyskalyr::dot(step, n);
    const float reach = cyskalyr::sqrt(2.0f * dist * kCapsuleLineGap / (cyskalyr::max)(cyskalyr::lengthSquared(drift), 1e-12f));

    const float at = cyskalyr::dot(closestOnA - axisA[0], u);
    const float b0 = cyskalyr::dot(axisB[0] - axisA[0], u);
    const float b1 = cyskalyr::dot(axisB[1] - axisA[0], u);
    const float first = (cyskalyr::max)((cyskalyr::max)(0.0f, (cyskalyr::min)(b0, b1)), at - reach);
    const float last = (cyskalyr::min)((cyskalyr::min)(lengthA, (cyskalyr::max)(b0, b1)), at + reach);
    const float ends[2] = {(cyskalyr::min)(first, at), (cyskalyr::max)(last, at)};
    if (ends[1] - ends[0] <= 0.1f * (cyskalyr::min)(radiusA, radiusB)) {
        return false;
    }
    for (uint32_t k = 0; k < 2; ++k) {
        const cyskalyr::Vec3 p = axisA[0] + u * ends[k];
        const cyskalyr::Vec3 q = axisB[0] + v * cyskalyr::clamp(cyskalyr::dot(p - axisB[0], v), 0.0f, lengthB);
        const float separation = cyskalyr::dot(q - p, n) - (radiusA + radiusB);
        if (separation <= specDist) {
            pushPoint(out, p + n * radiusA, q - n * radiusB, separation, makeFeature(kFeatCapsuleCapsule, 0, k + 1));
        }
    }
    return out.pointCount != 0;
}

bool collideCapsuleCapsule(
    const CapsuleShape& a,
    const cyskalyr::RigidTransform& tfA,
    const CapsuleShape& b,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Vec3 axisA[2] = {cyskalyr::transformPoint(tfA, {0.0f, 0.0f, -a.halfHeight()}),
                                     cyskalyr::transformPoint(tfA, {0.0f, 0.0f, a.halfHeight()})};
    const cyskalyr::Vec3 axisB[2] = {cyskalyr::transformPoint(tfB, {0.0f, 0.0f, -b.halfHeight()}),
                                     cyskalyr::transformPoint(tfB, {0.0f, 0.0f, b.halfHeight()})};

    cyskalyr::Vec3 cA, cB;
    closestPointsOnSegments(axisA[0], axisA[1], axisB[0], axisB[1], cA, cB);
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
    if (pushCapsuleLine(axisA, a.radius(), axisB, b.radius(), cA, n, dist, specDist, out)) {
        return true;
    }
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

// Sutherland-Hodgman clip against the half-space dist(p) <= 0.
template <typename DistFn>
inline int clipPolygon(
    const ClipVert* inVerts,
    int inCount,
    const DistFn& dist,
    uint32_t planeIndex,
    ClipVert* outVerts) noexcept {
    int outCount = 0;
    if (inCount <= 0) return 0;

    ClipVert prev = inVerts[inCount - 1];
    float prevDist = dist(prev.p);

    for (int i = 0; i < inCount; ++i) {
        const ClipVert cur = inVerts[i];
        const float curDist = dist(cur.p);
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

// The same against the half-space dot(planeNormal, p) <= planeOffset.
int clipPolygonAgainstPlane(
    const ClipVert* inVerts,
    int inCount,
    const cyskalyr::Vec3& planeNormal,
    float planeOffset,
    uint32_t planeIndex,
    ClipVert* outVerts) noexcept {
    return clipPolygon(
        inVerts, inCount,
        [&](const cyskalyr::Vec3& p) noexcept { return cyskalyr::dot(planeNormal, p) - planeOffset; },
        planeIndex, outVerts);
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

/// Two boxes for the 15 axis tests, written in the frame of box A: r[i][j] is axis j of B along axis i of A,
/// t the centre of B from the centre of A along the axes of A, and tB the same along the axes of B.
struct BoxPair {
    cyskalyr::Mat3 rotA;
    cyskalyr::Mat3 rotB;
    cyskalyr::Vec3 extA;
    cyskalyr::Vec3 extB;
    float r[3][3];
    float absR[3][3];
    float t[3];
    float tB[3];
};

inline void makeBoxPair(
    const BoxShape& boxA,
    const cyskalyr::RigidTransform& tfA,
    const BoxShape& boxB,
    const cyskalyr::RigidTransform& tfB,
    BoxPair& bp) noexcept {
    bp.rotA = cyskalyr::Mat3::fromQuat(tfA.rotation);
    bp.rotB = cyskalyr::Mat3::fromQuat(tfB.rotation);
    bp.extA = boxA.halfExtents();
    bp.extB = boxB.halfExtents();
    const cyskalyr::Vec3 d = tfB.translation - tfA.translation;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            bp.r[i][j] = cyskalyr::dot(bp.rotA[i], bp.rotB[j]);
            bp.absR[i][j] = cyskalyr::abs(bp.r[i][j]);
        }
        bp.t[i] = cyskalyr::dot(d, bp.rotA[i]);
        bp.tB[i] = cyskalyr::dot(d, bp.rotB[i]);
    }
}

/// Separation along face axis i of A.
inline float boxPairFaceA(const BoxPair& bp, int i) noexcept {
    const float reachB = bp.absR[i][0] * bp.extB.x + bp.absR[i][1] * bp.extB.y + bp.absR[i][2] * bp.extB.z;
    return cyskalyr::abs(bp.t[i]) - (bp.extA[i] + reachB);
}

/// Separation along face axis j of B.
inline float boxPairFaceB(const BoxPair& bp, int j) noexcept {
    const float reachA = bp.absR[0][j] * bp.extA.x + bp.absR[1][j] * bp.extA.y + bp.absR[2][j] * bp.extA.z;
    return cyskalyr::abs(bp.tB[j]) - (reachA + bp.extB[j]);
}

/// The cross product of edge i of A and edge j of B as an axis, `e_i x b_j` in the frame of A, not normalised:
/// its squared length, the centre of B along it and the separation along it. False when the edges are parallel
/// (no axis). The separation in cm is rawSep / sqrt(lenSq).
inline bool boxPairEdgeRaw(const BoxPair& bp, int i, int j, float& lenSq, float& alongAxis, float& rawSep) noexcept {
    const int i1 = (i + 1) % 3;
    const int i2 = (i + 2) % 3;
    const int j1 = (j + 1) % 3;
    const int j2 = (j + 2) % 3;
    lenSq = bp.r[i1][j] * bp.r[i1][j] + bp.r[i2][j] * bp.r[i2][j];
    if (lenSq <= 1e-6f) {
        return false;
    }
    alongAxis = bp.t[i2] * bp.r[i1][j] - bp.t[i1] * bp.r[i2][j];
    const float reachA = bp.extA[i1] * bp.absR[i2][j] + bp.extA[i2] * bp.absR[i1][j];
    const float reachB = bp.extB[j1] * bp.absR[i][j2] + bp.extB[j2] * bp.absR[i][j1];
    rawSep = cyskalyr::abs(alongAxis) - (reachA + reachB);
    return true;
}

/// Separation along SAT axis k (0..2 faces of A, 3..5 faces of B, 6..14 edge pairs), with the very operations of
/// collideBoxBox: `> specDist` here means collideBoxBox finds no contact.
inline float boxPairAxis(const BoxPair& bp, int k) noexcept {
    if (k < 3) return boxPairFaceA(bp, k);
    if (k < 6) return boxPairFaceB(bp, k - 3);
    float lenSq = 0.0f;
    float alongAxis = 0.0f;
    float rawSep = 0.0f;
    if (!boxPairEdgeRaw(bp, (k - 6) / 3, (k - 6) % 3, lenSq, alongAxis, rawSep)) {
        return -std::numeric_limits<float>::max();
    }
    return rawSep * (1.0f / cyskalyr::sqrt(lenSq));
}

/// Box against box: the 15 axes in the frame of A, then the incident face clipped in the frame of the reference
/// box, where its side planes are bounds on two coordinates. Fills the local points of the manifold too.
/// axisCache (optional) is a word the caller keeps for the pair: the axis that separated the boxes last time, as
/// k + 1, or 0. That axis is tested first: when it still separates them the answer is the one of the full test,
/// which rejects the pair on the first axis beyond specDist, whichever it is (Gregorius' SAT cache).
bool collideBoxBox(
    const BoxShape& boxA,
    const cyskalyr::RigidTransform& tfA,
    const BoxShape& boxB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out,
    uint32_t* axisCache = nullptr) noexcept {
    BoxPair bp;
    makeBoxPair(boxA, tfA, boxB, tfB, bp);

    uint32_t unusedCache = 0u;
    uint32_t& cache = (axisCache != nullptr) ? *axisCache : unusedCache;
    if (cache >= 1u && cache <= 15u && boxPairAxis(bp, static_cast<int>(cache) - 1) > specDist) {
        return false;
    }
    cache = 0u;

    float maxSep = -std::numeric_limits<float>::max();
    int bestAxis = -1; // 0..2: face A, 3..5: face B, 6..14: edge-edge

    for (int i = 0; i < 3; ++i) {
        const float sep = boxPairFaceA(bp, i);
        if (sep > specDist) {
            cache = static_cast<uint32_t>(i + 1);
            return false;
        }
        if (sep > maxSep) {
            maxSep = sep;
            bestAxis = i;
        }
    }
    for (int j = 0; j < 3; ++j) {
        const float sep = boxPairFaceB(bp, j);
        if (sep > specDist) {
            cache = static_cast<uint32_t>(3 + j + 1);
            return false;
        }
        if (sep > maxSep + 1e-3f) { // cm
            maxSep = sep;
            bestAxis = 3 + j;
        }
    }

    const float bestFaceSep = maxSep;
    float bestAlong = 0.0f;
    float bestInvLen = 0.0f;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            float lenSq = 0.0f;
            float alongAxis = 0.0f;
            float rawSep = 0.0f;
            if (!boxPairEdgeRaw(bp, i, j, lenSq, alongAxis, rawSep)) continue;
            // The axis is shorter than 1, so a negative rawSep is an upper bound of the separation: an axis at or
            // under zero cannot separate the boxes, and one under the value to beat cannot be the best. Most
            // axes stop here, without the square root.
            if (rawSep <= (cyskalyr::min)(0.0f, (cyskalyr::max)(maxSep, bestFaceSep + 0.5f))) continue;
            const float invLen = 1.0f / cyskalyr::sqrt(lenSq);
            const float sep = rawSep * invLen;
            if (sep > specDist) {
                cache = static_cast<uint32_t>(6 + i * 3 + j + 1);
                return false;
            }
            if (sep > maxSep && sep > bestFaceSep + 0.5f) { // cm
                maxSep = sep;
                bestAxis = 6 + i * 3 + j;
                bestAlong = alongAxis;
                bestInvLen = invLen;
            }
        }
    }

    if (bestAxis >= 6) {
        // Edge against edge, in the frame of A: the closest points of the two supporting edges.
        const int edgeA = (bestAxis - 6) / 3;
        const int edgeB = (bestAxis - 6) % 3;
        const int a1 = (edgeA + 1) % 3;
        const int a2 = (edgeA + 2) % 3;
        const cyskalyr::Vec3 colB[3] = {
            {bp.r[0][0], bp.r[1][0], bp.r[2][0]},
            {bp.r[0][1], bp.r[1][1], bp.r[2][1]},
            {bp.r[0][2], bp.r[1][2], bp.r[2][2]},
        };
        // Unit axis e_edgeA x b_edgeB, turned from A toward B.
        const float turn = (bestAlong < 0.0f) ? -bestInvLen : bestInvLen;
        cyskalyr::Vec3 axis = cyskalyr::Vec3::zero();
        axis[a1] = -colB[edgeB][a2] * turn;
        axis[a2] = colB[edgeB][a1] * turn;

        cyskalyr::Vec3 ptA = cyskalyr::Vec3::zero();
        ptA[a1] = (axis[a1] >= 0.0f) ? bp.extA[a1] : -bp.extA[a1];
        ptA[a2] = (axis[a2] >= 0.0f) ? bp.extA[a2] : -bp.extA[a2];
        cyskalyr::Vec3 dirA = cyskalyr::Vec3::zero();
        dirA[edgeA] = bp.extA[edgeA];

        const cyskalyr::Vec3 centerB{bp.t[0], bp.t[1], bp.t[2]};
        cyskalyr::Vec3 ptB = centerB;
        cyskalyr::Vec3 cornerB = cyskalyr::Vec3::zero(); // the middle of the edge of B, in the frame of B
        for (int k = 0; k < 3; ++k) {
            if (k == edgeB) continue;
            cornerB[k] = (cyskalyr::dot(colB[k], axis) <= 0.0f) ? bp.extB[k] : -bp.extB[k];
            ptB += colB[k] * cornerB[k];
        }
        const cyskalyr::Vec3 dirB = colB[edgeB] * bp.extB[edgeB];

        cyskalyr::Vec3 cA, cB;
        closestPointsOnSegments(ptA - dirA, ptA + dirA, ptB - dirB, ptB + dirB, cA, cB);
        const cyskalyr::Vec3 relB = cB - centerB;

        out.normal = bp.rotA * axis;
        ContactPoint cp{};
        cp.localPointA = cA;
        cp.localPointB = {cyskalyr::dot(colB[0], relB), cyskalyr::dot(colB[1], relB), cyskalyr::dot(colB[2], relB)};
        cp.worldPointA = tfA.translation + bp.rotA * cA;
        cp.worldPointB = tfA.translation + bp.rotA * cB;
        cp.separation = maxSep;
        cp.featureId = makeFeature(kFeatEdge, 0, static_cast<uint32_t>(bestAxis));
        out.addPoint(cp);
        return true;
    }

    // Face contact, in the frame of the reference box: col[a] is axis a of the incident box, center its centre.
    const bool refIsA = (bestAxis < 3);
    const int refAxis = refIsA ? bestAxis : (bestAxis - 3);
    const cyskalyr::RigidTransform& tfRef = refIsA ? tfA : tfB;
    const cyskalyr::Mat3& rotRef = refIsA ? bp.rotA : bp.rotB;
    const cyskalyr::Vec3& extRef = refIsA ? bp.extA : bp.extB;
    const cyskalyr::Vec3& extInc = refIsA ? bp.extB : bp.extA;
    cyskalyr::Vec3 col[3];
    cyskalyr::Vec3 center;
    float refSign; // the reference face is the one at refSign * extRef[refAxis]: the one turned to the other box
    if (refIsA) {
        for (int a = 0; a < 3; ++a) {
            col[a] = {bp.r[0][a], bp.r[1][a], bp.r[2][a]};
        }
        center = {bp.t[0], bp.t[1], bp.t[2]};
        refSign = (bp.t[refAxis] < 0.0f) ? -1.0f : 1.0f;
    } else {
        for (int a = 0; a < 3; ++a) {
            col[a] = {bp.r[a][0], bp.r[a][1], bp.r[a][2]};
        }
        center = {-bp.tB[0], -bp.tB[1], -bp.tB[2]};
        refSign = (bp.tB[refAxis] < 0.0f) ? 1.0f : -1.0f;
    }
    out.normal = rotRef[refAxis] * (refIsA ? refSign : -refSign);

    // Incident face: the face of the other box most opposed to the reference normal.
    int incAxis = 0;
    float minDot = std::numeric_limits<float>::max();
    float incSign = 1.0f;
    for (int a = 0; a < 3; ++a) {
        const float dPos = refSign * col[a][refAxis];
        if (dPos < minDot) { minDot = dPos; incAxis = a; incSign = 1.0f; }
        if (-dPos < minDot) { minDot = -dPos; incAxis = a; incSign = -1.0f; }
    }
    const int incU = (incAxis + 1) % 3;
    const int incV = (incAxis + 2) % 3;
    const cyskalyr::Vec3 incCenter = center + col[incAxis] * (incSign * extInc[incAxis]);
    const cyskalyr::Vec3 uVec = col[incU] * extInc[incU];
    const cyskalyr::Vec3 vVec = col[incV] * extInc[incV];

    // 4 incident vertices + 4 clip planes => at most 8 vertices.
    ClipVert polyA[16];
    ClipVert polyB[16];
    polyA[0] = {incCenter - uVec - vVec, clipVertexId(0)};
    polyA[1] = {incCenter + uVec - vVec, clipVertexId(1)};
    polyA[2] = {incCenter + uVec + vVec, clipVertexId(2)};
    polyA[3] = {incCenter - uVec + vVec, clipVertexId(3)};
    int count = 4;

    const int refU = (refAxis + 1) % 3;
    const int refV = (refAxis + 2) % 3;
    const float limitU = extRef[refU];
    const float limitV = extRef[refV];
    count = clipPolygon(polyA, count, [=](const cyskalyr::Vec3& p) noexcept { return p[refU] - limitU; }, 0u, polyB);
    count = clipPolygon(polyB, count, [=](const cyskalyr::Vec3& p) noexcept { return -p[refU] - limitU; }, 1u, polyA);
    count = clipPolygon(polyA, count, [=](const cyskalyr::Vec3& p) noexcept { return p[refV] - limitV; }, 2u, polyB);
    count = clipPolygon(polyB, count, [=](const cyskalyr::Vec3& p) noexcept { return -p[refV] - limitV; }, 3u, polyA);

    const uint32_t faces = (static_cast<uint32_t>(bestAxis) << 6)
        | static_cast<uint32_t>(incAxis * 2 + (incSign > 0.0f ? 0 : 1));
    const float refFace = refSign * extRef[refAxis];
    for (int i = 0; i < count; ++i) {
        const cyskalyr::Vec3& onInc = polyA[i].p;
        const float sep = refSign * onInc[refAxis] - extRef[refAxis];
        if (sep > specDist) continue;
        cyskalyr::Vec3 onRef = onInc;
        onRef[refAxis] = refFace;
        const cyskalyr::Vec3 rel = onInc - center;
        const cyskalyr::Vec3 incLocal{cyskalyr::dot(col[0], rel), cyskalyr::dot(col[1], rel), cyskalyr::dot(col[2], rel)};
        const cyskalyr::Vec3 worldInc = tfRef.translation + rotRef * onInc;
        const cyskalyr::Vec3 worldRef = tfRef.translation + rotRef * onRef;
        ContactPoint cp{};
        cp.localPointA = refIsA ? onRef : incLocal;
        cp.localPointB = refIsA ? incLocal : onRef;
        cp.worldPointA = refIsA ? worldRef : worldInc;
        cp.worldPointB = refIsA ? worldInc : worldRef;
        cp.separation = sep;
        cp.featureId = makeFeature(kFeatBoxFace, faces, polyA[i].id);
        out.addPoint(cp);
    }
    return out.pointCount > 0;
}

// ============================================================================
// Box-Capsule: the segment of the capsule against the box, in the frame of the box
// ============================================================================

/// Parameter s in [-1, 1] of the point c + s * h of a segment closest to the box of half extents e centred at the
/// origin. The squared distance to the box is convex in s and its half derivative g(s) is continuous, piecewise
/// linear and non-decreasing, with a change of slope where the segment crosses one of the six planes of the box:
/// the bracket of the zero of g is narrowed with those crossings (six at most), then g is linear inside it.
inline float closestParamSegmentBox(const cyskalyr::Vec3& c, const cyskalyr::Vec3& h, const cyskalyr::Vec3& e) noexcept {
    auto slope = [&](float s) noexcept {
        float g = 0.0f;
        for (int i = 0; i < 3; ++i) {
            const float p = c[i] + s * h[i];
            g += h[i] * (p - cyskalyr::clamp(p, -e[i], e[i]));
        }
        return g;
    };
    float lo = -1.0f;
    float hi = 1.0f;
    float gLo = slope(lo);
    if (gLo >= 0.0f) return lo;
    float gHi = slope(hi);
    if (gHi <= 0.0f) return hi;
    for (int i = 0; i < 3; ++i) {
        if (h[i] == 0.0f) continue;
        for (int side = 0; side < 2; ++side) {
            const float s = ((side == 0 ? -e[i] : e[i]) - c[i]) / h[i];
            if (!(s > lo && s < hi)) continue;
            const float g = slope(s);
            if (g < 0.0f) {
                lo = s;
                gLo = g;
            } else {
                hi = s;
                gHi = g;
            }
        }
    }
    return lo + (hi - lo) * (-gLo / (gHi - gLo));
}

/// Box (A) against capsule (B). The normal goes from the box toward the capsule. One point, or two when the
/// capsule lies on a face of the box. Fills the local points of the manifold too.
bool collideBoxCapsule(
    const BoxShape& box,
    const cyskalyr::RigidTransform& tfBox,
    const CapsuleShape& cap,
    const cyskalyr::RigidTransform& tfCap,
    float specDist,
    ContactManifold& out) noexcept {
    const cyskalyr::Mat3 rot = cyskalyr::Mat3::fromQuat(tfBox.rotation);
    const cyskalyr::Vec3 e = box.halfExtents();
    const float radius = cap.radius();
    const float reach = radius + specDist;

    // The segment in the frame of the box: centre c, half vector h.
    const cyskalyr::Vec3 dWorld = tfCap.translation - tfBox.translation;
    const cyskalyr::Vec3 hWorld = cyskalyr::transformDirection(tfCap, {0.0f, 0.0f, cap.halfHeight()});
    const cyskalyr::Vec3 c{cyskalyr::dot(dWorld, rot[0]), cyskalyr::dot(dWorld, rot[1]), cyskalyr::dot(dWorld, rot[2])};
    const cyskalyr::Vec3 h{cyskalyr::dot(hWorld, rot[0]), cyskalyr::dot(hWorld, rot[1]), cyskalyr::dot(hWorld, rot[2])};
    for (int i = 0; i < 3; ++i) {
        if (cyskalyr::abs(c[i]) - cyskalyr::abs(h[i]) - e[i] > reach) return false;
    }

    const float s = closestParamSegmentBox(c, h, e);
    const cyskalyr::Vec3 onSegment = c + h * s;
    const cyskalyr::Vec3 onBox{
        cyskalyr::clamp(onSegment.x, -e.x, e.x),
        cyskalyr::clamp(onSegment.y, -e.y, e.y),
        cyskalyr::clamp(onSegment.z, -e.z, e.z),
    };
    const cyskalyr::Vec3 delta = onSegment - onBox;
    const float distSq = cyskalyr::lengthSquared(delta);
    if (distSq > reach * reach) return false;

    // Points are given in the frame of the box: a on the box, b on the capsule.
    auto push = [&](const cyskalyr::Vec3& a, const cyskalyr::Vec3& b, float sep, uint32_t fid) noexcept {
        ContactPoint cp{};
        cp.localPointA = a;
        cp.worldPointA = tfBox.translation + rot * a;
        cp.worldPointB = tfBox.translation + rot * b;
        cp.localPointB = cyskalyr::inverseTransformPoint(tfCap, cp.worldPointB);
        cp.separation = sep;
        cp.featureId = fid;
        out.addPoint(cp);
    };
    // Capsule lying on face `axis` (side faceSign) of the box: the segment clipped by the four side planes of the
    // face, one point per end. False when the capsule does not lie on it: the caller then gives its one point.
    const float hLenSq = cyskalyr::lengthSquared(h);
    auto lyingOnFace = [&](int axis, float faceSign) noexcept -> bool {
        if (hLenSq <= 2.5e-5f || cyskalyr::abs(h[axis]) > 0.3f * cyskalyr::sqrt(hLenSq)) { // cm^2
            return false;
        }
        float s0 = -1.0f;
        float s1 = 1.0f;
        uint32_t id0 = clipVertexId(0);
        uint32_t id1 = clipVertexId(1);
        for (int k = 1; k <= 2; ++k) {
            const int u = (axis + k) % 3;
            for (int side = 0; side < 2; ++side) {
                const float sign = (side == 0) ? 1.0f : -1.0f;
                const float f0 = sign * (c[u] - h[u]) - e[u];
                const float f1 = sign * (c[u] + h[u]) - e[u];
                const uint32_t plane = static_cast<uint32_t>((k - 1) * 2 + side);
                if (f0 > 0.0f && f1 > 0.0f) return false;
                if (f0 > 0.0f) {
                    const float cut = -1.0f + 2.0f * (f0 / (f0 - f1));
                    if (cut > s0) { s0 = cut; id0 = clipEnterId(plane); }
                } else if (f1 > 0.0f) {
                    const float cut = -1.0f + 2.0f * (f0 / (f0 - f1));
                    if (cut < s1) { s1 = cut; id1 = clipExitId(plane); }
                }
            }
        }
        if (s0 > s1) return false;
        const uint32_t faces = static_cast<uint32_t>(axis * 2 + (faceSign > 0.0f ? 0 : 1));
        const float ends[2] = {s0, s1};
        const uint32_t ids[2] = {id0, id1};
        for (int k = 0; k < 2; ++k) {
            const cyskalyr::Vec3 core = c + h * ends[k];
            const float sep = (faceSign * core[axis] - e[axis]) - radius;
            if (sep > specDist) continue;
            cyskalyr::Vec3 a = core;
            a[axis] = faceSign * e[axis];
            cyskalyr::Vec3 b = core;
            b[axis] -= faceSign * radius;
            push(a, b, sep, makeFeature(kFeatCapsuleFace, faces, ids[k]));
        }
        if (out.pointCount == 0) return false;
        out.normal = rot[axis] * faceSign;
        return true;
    };

    if (distSq > kGjkTouchDistSq) {
        // The segment is outside the box: the normal is the direction of the closest points.
        const float dist = cyskalyr::sqrt(distSq);
        const cyskalyr::Vec3 n = delta * (1.0f / dist);
        int axis = 0;
        if (cyskalyr::abs(n.y) > cyskalyr::abs(n[axis])) axis = 1;
        if (cyskalyr::abs(n.z) > cyskalyr::abs(n[axis])) axis = 2;
        if (cyskalyr::abs(n[axis]) > 0.95f && lyingOnFace(axis, n[axis] > 0.0f ? 1.0f : -1.0f)) {
            // The two points measure the capsule over the face. When the box is nearest by an edge beside that
            // face, they can be off the real distance (an end of the capsule lower than the face, beyond the
            // edge): the manifold of the face is kept only when it agrees with the closest points.
            float nearest = out.points[0].separation;
            for (uint8_t i = 1; i < out.pointCount; ++i) {
                nearest = (cyskalyr::min)(nearest, out.points[i].separation);
            }
            if (cyskalyr::abs(nearest - (dist - radius)) <= 0.05f) { // cm
                return true;
            }
            out.pointCount = 0;
        }
        out.normal = rot * n;
        push(onBox, onSegment - n * radius, dist - radius, makeFeature(kFeatGjkPoint, 0, 0));
        return true;
    }

    // The segment enters the box: the axis of least penetration among the three faces of the box and the three
    // cross products of its edges with the segment (the faces of the Minkowski difference of a box and a segment).
    float best = -std::numeric_limits<float>::max();
    int bestAxis = 0;
    for (int i = 0; i < 3; ++i) {
        const float sep = cyskalyr::abs(c[i]) - cyskalyr::abs(h[i]) - e[i];
        if (sep > best) {
            best = sep;
            bestAxis = i;
        }
    }
    cyskalyr::Vec3 edgeNormal = cyskalyr::Vec3::zero();
    for (int i = 0; i < 3; ++i) {
        const int i1 = (i + 1) % 3;
        const int i2 = (i + 2) % 3;
        const float lenSq = h[i1] * h[i1] + h[i2] * h[i2];
        if (lenSq <= 1e-6f * hLenSq || lenSq <= 1e-12f) continue;
        // Axis e_i x h: (-h[i2], h[i1]) on (i1, i2).
        const float along = c[i2] * h[i1] - c[i1] * h[i2];
        const float invLen = 1.0f / cyskalyr::sqrt(lenSq);
        const float sep = (cyskalyr::abs(along) - (e[i1] * cyskalyr::abs(h[i2]) + e[i2] * cyskalyr::abs(h[i1]))) * invLen;
        if (sep > best + 1e-3f) { // cm
            best = sep;
            bestAxis = 3 + i;
            const float turn = (along < 0.0f) ? -invLen : invLen;
            edgeNormal = cyskalyr::Vec3::zero();
            edgeNormal[i1] = -h[i2] * turn;
            edgeNormal[i2] = h[i1] * turn;
        }
    }
    if (bestAxis < 3) {
        const float faceSign = (c[bestAxis] < 0.0f) ? -1.0f : 1.0f;
        if (lyingOnFace(bestAxis, faceSign)) {
            return true;
        }
        // The end of the segment that is deepest under the face.
        const float along = faceSign * h[bestAxis];
        const cyskalyr::Vec3 core = c + h * ((along > 0.0f) ? -1.0f : ((along < 0.0f) ? 1.0f : 0.0f));
        cyskalyr::Vec3 a = core;
        a[bestAxis] = faceSign * e[bestAxis];
        cyskalyr::Vec3 b = core;
        b[bestAxis] -= faceSign * radius;
        out.normal = rot[bestAxis] * faceSign;
        push(a, b, (faceSign * core[bestAxis] - e[bestAxis]) - radius, makeFeature(kFeatGjkPoint, 0, 0));
        return true;
    }
    const int edge = bestAxis - 3;
    {
        // An edge axis close to a face normal: the capsule may still lie on that face.
        int axis = 0;
        if (cyskalyr::abs(edgeNormal.y) > cyskalyr::abs(edgeNormal[axis])) axis = 1;
        if (cyskalyr::abs(edgeNormal.z) > cyskalyr::abs(edgeNormal[axis])) axis = 2;
        if (cyskalyr::abs(edgeNormal[axis]) > 0.95f && lyingOnFace(axis, edgeNormal[axis] > 0.0f ? 1.0f : -1.0f)) {
            return true;
        }
    }
    cyskalyr::Vec3 corner = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 half = cyskalyr::Vec3::zero();
    for (int k = 0; k < 3; ++k) {
        if (k == edge) {
            half[k] = e[k];
        } else {
            corner[k] = (edgeNormal[k] >= 0.0f) ? e[k] : -e[k];
        }
    }
    cyskalyr::Vec3 onCore, onEdge;
    closestPointsOnSegments(c - h, c + h, corner - half, corner + half, onCore, onEdge);
    out.normal = rot * edgeNormal;
    push(onCore - edgeNormal * best, onCore - edgeNormal * radius, best - radius, makeFeature(kFeatGjkPoint, 0, 0));
    return true;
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

/// The caps of a cylinder as polygons, fixed to it (cosine and sine of each corner). A cap passes at most 2 % of the
/// radius beyond the sides.
constexpr int kCapSides = 16;
constexpr float kCapCorners[kCapSides][2] = {
    {1.0f, 0.0f}, {0.92387953f, 0.38268343f}, {0.70710678f, 0.70710678f}, {0.38268343f, 0.92387953f},
    {0.0f, 1.0f}, {-0.38268343f, 0.92387953f}, {-0.70710678f, 0.70710678f}, {-0.92387953f, 0.38268343f},
    {-1.0f, 0.0f}, {-0.92387953f, -0.38268343f}, {-0.70710678f, -0.70710678f}, {-0.38268343f, -0.92387953f},
    {0.0f, -1.0f}, {0.38268343f, -0.92387953f}, {0.70710678f, -0.70710678f}, {0.92387953f, -0.38268343f},
};

int cylinderCap(
    const CylinderShape& cylinder,
    const cyskalyr::RigidTransform& tf,
    const cyskalyr::Vec3& dir,
    ClipVert outPoly[kCapSides],
    cyskalyr::Vec3& outN,
    float& outOff,
    uint32_t& outFaceId) noexcept {
    const cyskalyr::Mat3 rot = cyskalyr::Mat3::fromQuat(tf.rotation);
    const float side = (cyskalyr::dot(rot[2], dir) < 0.0f) ? -1.0f : 1.0f;
    outFaceId = (side < 0.0f) ? 1u : 0u;
    outN = rot[2] * side;
    outOff = cyskalyr::dot(outN, tf.translation) + cylinder.halfHeight();
    const cyskalyr::Vec3 center = tf.translation + outN * cylinder.halfHeight();
    const cyskalyr::Vec3 x = rot[0] * cylinder.radius();
    const cyskalyr::Vec3 y = rot[1] * cylinder.radius();
    for (int k = 0; k < kCapSides; ++k) {
        outPoly[k] = {center + x * kCapCorners[k][0] + y * kCapCorners[k][1], clipVertexId(static_cast<uint32_t>(k))};
    }
    return kCapSides;
}

// Face of a polytope view, or cap of a cylinder, whose outward normal is most aligned with dir. Returns the vertex
// count (0 if none).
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
        outN = fpm::normalizeOr(cyskalyr::transformDirection(v.tf, face.normal), dir, 1e-6f);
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
    if (t == ShapeType::Cylinder) {
        return cylinderCap(static_cast<const CylinderShape&>(*v.shape), v.tf, dir, outPoly, outN, outOff, outFaceId);
    }
    return 0;
}

// Face-face clipping manifold between two polytopes, or caps of cylinders. n points from A toward B. Below minAlign
// (cosine between n and the best face, 45 degrees by default) this is an edge contact.
bool buildPolytopeManifold(
    const ConvexView& A,
    const ConvexView& B,
    const cyskalyr::Vec3& n,
    float specDist,
    bool preferB,
    ContactManifold& out,
    float minAlign = 0.7f) noexcept {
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
    constexpr float kRefBias = 0.02f;   // deterministic preference to avoid ref-face flip-flop
    const bool refIsA = preferB ? (alignA > alignB + kRefBias) : (alignA + kRefBias >= alignB);
    const float refAlign = refIsA ? alignA : alignB;
    if (refAlign < minAlign) {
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

/// The axis of a capsule or of a cylinder, and its radius.
struct RoundAxis {
    cyskalyr::Vec3 ends[2];
    float radius;
};

RoundAxis roundAxis(const ConvexView& v) noexcept {
    float halfHeight = 0.0f;
    float radius = 0.0f;
    if (v.isCapsule()) {
        const auto& capsule = static_cast<const CapsuleShape&>(*v.shape);
        halfHeight = capsule.halfHeight();
        radius = capsule.radius();
    } else {
        const auto& cylinder = static_cast<const CylinderShape&>(*v.shape);
        halfHeight = cylinder.halfHeight();
        radius = cylinder.radius();
    }
    return {{cyskalyr::transformPoint(v.tf, {0.0f, 0.0f, -halfHeight}), cyskalyr::transformPoint(v.tf, {0.0f, 0.0f, halfHeight})}, radius};
}

/// From the axis of a cylinder to the line of its side that is furthest along dir (dir is not along the axis).
cyskalyr::Vec3 cylinderSideOffset(const RoundAxis& axis, const cyskalyr::Vec3& dir) noexcept {
    const cyskalyr::Vec3 along = fpm::normalizeOr(axis.ends[1] - axis.ends[0], cyskalyr::Vec3::zero(), 1e-6f);
    return fpm::normalizeOr(dir - along * cyskalyr::dot(dir, along), dir, 1e-6f) * axis.radius;
}

// Capsule or cylinder lying on a polytope face or on the cap of a cylinder: clip the line of its side that faces it
// against the face side planes (up to 2 points).
bool buildCapsuleFaceManifold(
    const ConvexView& capV,
    const ConvexView& polyV,
    bool capsuleIsA,
    const cyskalyr::Vec3& nAtoB,
    float specDist,
    ContactManifold& out) noexcept {
    const RoundAxis axis = roundAxis(capV);
    const cyskalyr::Vec3 seg = axis.ends[1] - axis.ends[0];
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
    const cyskalyr::Vec3 toSide = capV.isCylinder() ? cylinderSideOffset(axis, -faceN) : -faceN * axis.radius;
    const cyskalyr::Vec3 c0 = axis.ends[0] + toSide;
    const cyskalyr::Vec3 c1 = axis.ends[1] + toSide;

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
        const cyskalyr::Vec3 onCapsule = c0 + seg * ts[k];
        const float sep = cyskalyr::dot(faceN, onCapsule) - faceOff;
        if (sep > specDist) continue;
        const cyskalyr::Vec3 onPoly = onCapsule - faceN * sep;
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

/// The edge of the best face of a polytope toward dir that goes furthest that way.
bool polytopeEdge(const ConvexView& v, const cyskalyr::Vec3& dir, cyskalyr::Vec3 (&outEnds)[2]) noexcept {
    ClipVert face[kMaxFaceVerts];
    cyskalyr::Vec3 faceN{};
    float faceOff = 0.0f;
    uint32_t faceId = 0;
    const int count = extractFace(v, dir, face, faceN, faceOff, faceId);
    if (count < 3) {
        return false;
    }
    float best = -std::numeric_limits<float>::max();
    for (int i = 0; i < count; ++i) {
        const cyskalyr::Vec3& p = face[i].p;
        const cyskalyr::Vec3& q = face[(i + 1) % count].p;
        const float reach = (cyskalyr::min)(cyskalyr::dot(p, dir), cyskalyr::dot(q, dir));
        if (reach > best) {
            best = reach;
            outEnds[0] = p;
            outEnds[1] = q;
        }
    }
    return true;
}

// Contacts of a cylinder. Its caps are flat, its side is straight: what it lays on another shape is a polygon or a
// line, cut to the part that is above the other shape. A drum past the edge of a platform is carried by its overlap
// only, and one that stands on a floor by the same points from one step to the next.
bool buildCylinderManifold(
    const ConvexView& A,
    const ConvexView& B,
    const ConvexDistanceResult& closest,
    float specDist,
    bool preferB,
    ContactManifold& out) noexcept {
    constexpr float kFaceAlign = 0.95f; // beyond 18 degrees, the closest points are on an edge
    const cyskalyr::Vec3& n = closest.normal;
    const auto isRound = [](const ConvexView& v) noexcept { return v.isCapsule() || v.isCylinder(); };
    if (!((A.isPolytope() || isRound(A)) && (B.isPolytope() || isRound(B)))) {
        return false; // a sphere: one point
    }
    // A cylinder shows its cap or its side, a capsule its side.
    const auto axisDirection = [](const ConvexView& v) noexcept {
        return cyskalyr::rotate(v.tf.rotation, cyskalyr::Vec3::unitZ());
    };
    const auto showsSide = [&](const ConvexView& v) noexcept {
        return isRound(v) && (v.isCapsule() || cyskalyr::abs(cyskalyr::dot(axisDirection(v), n)) < 0.7f);
    };
    const bool sideA = showsSide(A);
    const bool sideB = showsSide(B);

    if (!sideA && !sideB) {
        if (!buildPolytopeManifold(A, B, n, specDist, preferB, out, kFaceAlign)) {
            return false;
        }
        // Tilted, the cylinder touches with the round of its rim, a little lower than the corners of the polygon.
        float deepest = std::numeric_limits<float>::max();
        for (uint8_t i = 0; i < out.pointCount; ++i) {
            deepest = (cyskalyr::min)(deepest, out.points[i].separation);
        }
        const float rim = cyskalyr::dot(closest.pointB - closest.pointA, out.normal);
        if (rim < deepest - 0.01f) { // cm
            pushPoint(out, closest.pointA, closest.pointB, rim, makeFeature(kFeatGjkPoint, 0, 0));
        }
        return true;
    }
    if (!(sideA && sideB)
        && buildCapsuleFaceManifold(sideA ? A : B, sideA ? B : A, sideA, n, specDist, out)) {
        return true;
    }

    // Two lines: the sides of two round shapes, or a side against the edge of a polytope. The closest points of the two
    // axes give the normal better than those of the round surfaces, known to about a degree.
    RoundAxis lines[2];
    const ConvexView* const views[2] = {&A, &B};
    for (int i = 0; i < 2; ++i) {
        if (isRound(*views[i])) {
            lines[i] = roundAxis(*views[i]);
        } else {
            lines[i].radius = 0.0f;
            if (!polytopeEdge(*views[i], (i == 0) ? n : -n, lines[i].ends)) {
                return false;
            }
        }
    }
    cyskalyr::Vec3 cA, cB;
    closestPointsOnSegments(lines[0].ends[0], lines[0].ends[1], lines[1].ends[0], lines[1].ends[1], cA, cB);
    const float dist = cyskalyr::length(cB - cA);
    if (dist <= kLengthEpsilon) {
        return false;
    }
    ContactManifold m{};
    m.normal = (cB - cA) * (1.0f / dist);
    if (cyskalyr::dot(m.normal, n) < 0.99f) {
        return false; // the closest points are elsewhere: on a cap, on another edge
    }
    for (int i = 0; i < 2; ++i) {
        if (views[i]->isCylinder()) {
            if (cyskalyr::abs(cyskalyr::dot(axisDirection(*views[i]), m.normal)) > 0.1f) {
                return false; // at the end of the line, on the rim
            }
            const cyskalyr::Vec3 toOther = (i == 0) ? m.normal : -m.normal;
            const cyskalyr::Vec3 shift = cylinderSideOffset(lines[i], toOther) - toOther * lines[i].radius;
            lines[i].ends[0] += shift;
            lines[i].ends[1] += shift;
            ((i == 0) ? cA : cB) += shift;
        }
    }
    if (!pushCapsuleLine(lines[0].ends, lines[0].radius, lines[1].ends, lines[1].radius, cA, m.normal, dist, specDist, m)) {
        const cyskalyr::Vec3 pA = cA + m.normal * lines[0].radius;
        const cyskalyr::Vec3 pB = cB - m.normal * lines[1].radius;
        const float separation = cyskalyr::dot(pB - pA, m.normal);
        if (separation > specDist) {
            return false;
        }
        pushPoint(m, pA, pB, separation, makeFeature(kFeatCapsuleCapsule, 0, 0));
    }
    out = m;
    return true;
}

bool collideConvexGeneral(
    const ConvexView& A,
    const ConvexView& B,
    float specDist,
    bool preferB,
    ContactManifold& out,
    cyskalyr::Vec3* separatingDirection = nullptr) noexcept {
    ConvexDistanceResult dr{};
    if (!convexSignedDistance(A.core(), B.core(), specDist, dr, separatingDirection)) {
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

    if ((A.isCylinder() || B.isCylinder()) && buildCylinderManifold(A, B, dr, specDist, preferB, out)) {
        return true;
    }

    out.pointCount = 0;
    out.normal = n;
    pushPoint(out, dr.pointA, dr.pointB, dr.separation, makeFeature(kFeatGjkPoint, 0, 0));
    return true;
}

/// True when the local bounds of two convex shapes, as oriented boxes, are clearly more than specDist apart along
/// a face axis of one of them. The shapes lie inside their bounds, so they are at least as far apart and the
/// general test would find no contact: it is skipped. The margin (0.05 cm plus a thousandth of the sizes) is far
/// above the error of that test, so a pair it would keep is never rejected here.
bool orientedBoundsApart(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float specDist) noexcept {
    const cyskalyr::Aabb boundsA = shapeA.localBounds();
    const cyskalyr::Aabb boundsB = shapeB.localBounds();
    const cyskalyr::Vec3 extA = boundsA.extents();
    const cyskalyr::Vec3 extB = boundsB.extents();
    const cyskalyr::Mat3 rotA = cyskalyr::Mat3::fromQuat(tfA.rotation);
    const cyskalyr::Mat3 rotB = cyskalyr::Mat3::fromQuat(tfB.rotation);
    const cyskalyr::Vec3 centerA = tfA.translation + rotA * boundsA.center();
    const cyskalyr::Vec3 centerB = tfB.translation + rotB * boundsB.center();
    const cyskalyr::Vec3 d = centerB - centerA;
    const float limit = specDist + 0.05f + 1e-3f * (extA.x + extA.y + extA.z + extB.x + extB.y + extB.z);
    float absR[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            absR[i][j] = cyskalyr::abs(cyskalyr::dot(rotA[i], rotB[j]));
        }
    }
    for (int i = 0; i < 3; ++i) {
        const float reach = extA[i] + absR[i][0] * extB.x + absR[i][1] * extB.y + absR[i][2] * extB.z;
        if (cyskalyr::abs(cyskalyr::dot(d, rotA[i])) - reach > limit) return true;
    }
    for (int j = 0; j < 3; ++j) {
        const float reach = extB[j] + absR[0][j] * extA.x + absR[1][j] * extA.y + absR[2][j] * extA.z;
        if (cyskalyr::abs(cyskalyr::dot(d, rotB[j])) - reach > limit) return true;
    }
    return false;
}

// Pair cache of two convex shapes that go through the general test: the direction that separated them, on 24
// bits (octahedral, 12 bits per coordinate). Any unit direction gives a valid lower bound on the distance, so the
// rounding only makes the shortcut a little less effective.
constexpr uint32_t kCacheDirection = 0x80000000u;

uint32_t encodeDirection(const cyskalyr::Vec3& n) noexcept {
    const float l1 = cyskalyr::abs(n.x) + cyskalyr::abs(n.y) + cyskalyr::abs(n.z);
    if (!(l1 > 0.0f)) return 0u;
    float ox = n.x / l1;
    float oy = n.y / l1;
    if (n.z < 0.0f) {
        const float fx = (1.0f - cyskalyr::abs(oy)) * (ox >= 0.0f ? 1.0f : -1.0f);
        const float fy = (1.0f - cyskalyr::abs(ox)) * (oy >= 0.0f ? 1.0f : -1.0f);
        ox = fx;
        oy = fy;
    }
    auto quantize = [](float v) noexcept -> uint32_t {
        const float q = (v * 0.5f + 0.5f) * 4095.0f + 0.5f;
        return q <= 0.0f ? 0u : (q >= 4095.0f ? 4095u : static_cast<uint32_t>(q));
    };
    return kCacheDirection | (quantize(ox) << 12) | quantize(oy);
}

cyskalyr::Vec3 decodeDirection(uint32_t cache) noexcept {
    const float ox = static_cast<float>((cache >> 12) & 0xFFFu) * (2.0f / 4095.0f) - 1.0f;
    const float oy = static_cast<float>(cache & 0xFFFu) * (2.0f / 4095.0f) - 1.0f;
    cyskalyr::Vec3 n{ox, oy, 1.0f - cyskalyr::abs(ox) - cyskalyr::abs(oy)};
    if (n.z < 0.0f) {
        n.x = (1.0f - cyskalyr::abs(oy)) * (ox >= 0.0f ? 1.0f : -1.0f);
        n.y = (1.0f - cyskalyr::abs(ox)) * (oy >= 0.0f ? 1.0f : -1.0f);
    }
    return cyskalyr::normalizeOr(n, cyskalyr::Vec3::unitZ(), 1e-6f);
}

/// True when the local bounds of a convex shape, as an oriented box, are clearly more than specDist away from a
/// triangle (vertices w, in the frame of tfC's parent) along a face axis of the box, the normal of the triangle or
/// the side plane of one of its edges. The shape lies inside its bounds, so it is at least as far and the general
/// test would find no contact. Same margin as orientedBoundsApart, plus the rounding of a far-away shape.
bool orientedBoundsApartFromTriangle(
    const Shape& convex,
    const cyskalyr::RigidTransform& tfC,
    const cyskalyr::Vec3 w[3],
    float specDist) noexcept {
    const cyskalyr::Aabb bounds = convex.localBounds();
    const cyskalyr::Vec3 ext = bounds.extents();
    const cyskalyr::Vec3 center = bounds.center();
    const cyskalyr::Vec3 v0 = cyskalyr::inverseTransformPoint(tfC, w[0]) - center;
    const cyskalyr::Vec3 v1 = cyskalyr::inverseTransformPoint(tfC, w[1]) - center;
    const cyskalyr::Vec3 v2 = cyskalyr::inverseTransformPoint(tfC, w[2]) - center;
    const cyskalyr::Vec3& t = tfC.translation;
    const float limit = specDist + 0.05f + 1e-3f * (ext.x + ext.y + ext.z)
        + 1e-5f * (cyskalyr::abs(t.x) + cyskalyr::abs(t.y) + cyskalyr::abs(t.z));
    // Faces of the box.
    for (int i = 0; i < 3; ++i) {
        const float lo = (cyskalyr::min)(v0[i], (cyskalyr::min)(v1[i], v2[i]));
        const float hi = (cyskalyr::max)(v0[i], (cyskalyr::max)(v1[i], v2[i]));
        if (lo - ext[i] > limit || -ext[i] - hi > limit) return true;
    }
    // Plane of the triangle, then the side planes of its edges (outward: edge x normal). Axes are not unit:
    // a gap g along an axis of length len is a distance g / len, compared squared.
    const cyskalyr::Vec3 n = cyskalyr::cross(v1 - v0, v2 - v0);
    const float nSq = cyskalyr::lengthSquared(n);
    if (!(nSq > 1e-12f)) return false;
    const float limitSq = limit * limit;
    auto reach = [&ext](const cyskalyr::Vec3& axis) noexcept {
        return ext.x * cyskalyr::abs(axis.x) + ext.y * cyskalyr::abs(axis.y) + ext.z * cyskalyr::abs(axis.z);
    };
    const float planeGap = cyskalyr::abs(cyskalyr::dot(v0, n)) - reach(n);
    if (planeGap > 0.0f && planeGap * planeGap > limitSq * nSq) return true;
    const cyskalyr::Vec3 verts[3] = {v0, v1, v2};
    for (int e = 0; e < 3; ++e) {
        const cyskalyr::Vec3 outward = cyskalyr::cross(verts[(e + 1) % 3] - verts[e], n);
        // The triangle is on the inner side of the plane through its edge; the box reaches -reach along outward.
        const float gap = -cyskalyr::dot(verts[e], outward) - reach(outward);
        if (gap > 0.0f && gap * gap > limitSq * cyskalyr::lengthSquared(outward)) return true;
    }
    return false;
}

// Smallest and largest dot(axis, vertex) over the vertices of a hull.
inline void hullProjection(const ConvexHullShape::SatData& sat, const cyskalyr::Vec3& axis, float& outMin, float& outMax) noexcept {
    namespace simd = cyskalyr::simd;
    const simd::Float4 ax = simd::splat(axis.x);
    const simd::Float4 ay = simd::splat(axis.y);
    const simd::Float4 az = simd::splat(axis.z);
    simd::Float4 lo = simd::splat(std::numeric_limits<float>::max());
    simd::Float4 hi = simd::splat(-std::numeric_limits<float>::max());
    const uint32_t padded = (sat.vertexCount + 3u) & ~3u;
    for (uint32_t i = 0; i < padded; i += 4) {
        const simd::Float4 d = (simd::load4(&sat.vertexX[i]) * ax + simd::load4(&sat.vertexY[i]) * ay) + simd::load4(&sat.vertexZ[i]) * az;
        lo = (simd::min)(lo, d);
        hi = (simd::max)(hi, d);
    }
    float l[4];
    float h[4];
    simd::store4(l, lo);
    simd::store4(h, hi);
    outMin = (cyskalyr::min)((cyskalyr::min)(l[0], l[1]), (cyskalyr::min)(l[2], l[3]));
    outMax = (cyskalyr::max)((cyskalyr::max)(h[0], h[1]), (cyskalyr::max)(h[2], h[3]));
}

// Polygon of face `faceIdx` of a hull, in the frame of the hull. Returns the vertex count (0 if none).
inline int hullFacePolygon(const ConvexHullShape& hull, uint32_t faceIdx, ClipVert* outPoly) noexcept {
    const ConvexFace& face = hull.faces()[faceIdx];
    if (face.indexCount < 3) return 0;
    const uint32_t total = face.indexCount;
    const uint32_t cnt = (std::min)(total, static_cast<uint32_t>(kMaxFaceVerts));
    for (uint32_t k = 0; k < cnt; ++k) {
        // Deterministic reduction for oversized faces: evenly strided subset (still convex).
        const uint32_t src = (total <= static_cast<uint32_t>(kMaxFaceVerts))
            ? k
            : static_cast<uint32_t>((static_cast<uint64_t>(k) * total) / static_cast<uint64_t>(cnt));
        outPoly[k] = {hull.vertices()[hull.faceIndices()[face.firstIndex + src]], clipVertexId(k)};
    }
    return static_cast<int>(cnt);
}

// Dedicated SAT hull-hull (computed in the frame of A) with face clipping. The axes are the faces of both hulls
// and the cross products of the edges that make a face of their Minkowski difference (Gregorius, "The Separating
// Axis Test between Convex Polyhedra"). Returns 1 for a contact, 0 for none (`separating` then holds a world
// direction, from A toward B, along which they are more than specDist apart) and -1 when the caller must take
// the general path: too many edges come near the contact to be looked at pair by pair, which only a deep
// penetration does, or the hulls face each other by a vertex or an edge that no axis of the test describes.
int collideHullHull(
    const ConvexHullShape& hullA,
    const ConvexHullShape::SatData& satA,
    const cyskalyr::RigidTransform& tfA,
    const ConvexHullShape& hullB,
    const ConvexHullShape::SatData& satB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out,
    cyskalyr::Vec3& separating) noexcept {
    namespace simd = cyskalyr::simd;
    constexpr size_t kMaxV = ConvexHullShape::kSatMaxVertices;
    constexpr size_t kMaxF = ConvexHullShape::kSatMaxFaces;
    constexpr float kLowest = -std::numeric_limits<float>::max();

    const cyskalyr::Mat3 rotA = cyskalyr::Mat3::fromQuat(tfA.rotation);
    const cyskalyr::Mat3 rotB = cyskalyr::Mat3::fromQuat(tfB.rotation);
    float r[3][3]; // r[i][j]: axis j of B along axis i of A
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            r[i][j] = cyskalyr::dot(rotA[i], rotB[j]);
        }
    }
    const cyskalyr::Vec3 dWorld = tfB.translation - tfA.translation;
    const cyskalyr::Vec3 origin{cyskalyr::dot(dWorld, rotA[0]), cyskalyr::dot(dWorld, rotA[1]), cyskalyr::dot(dWorld, rotA[2])};
    auto toFrameA = [&](const cyskalyr::Vec3& v) noexcept {
        return cyskalyr::Vec3{
            ((r[0][0] * v.x + r[0][1] * v.y) + r[0][2] * v.z) + origin.x,
            ((r[1][0] * v.x + r[1][1] * v.y) + r[1][2] * v.z) + origin.y,
            ((r[2][0] * v.x + r[2][1] * v.y) + r[2][2] * v.z) + origin.z,
        };
    };

    const uint32_t vcA = satA.vertexCount;
    const uint32_t fcA = satA.faceCount;
    const uint32_t vcB = satB.vertexCount;
    const uint32_t fcB = satB.faceCount;
    const uint32_t paddedVA = (vcA + 3u) & ~3u;
    const uint32_t paddedFA = (fcA + 3u) & ~3u;
    const uint32_t paddedVB = (vcB + 3u) & ~3u;
    const uint32_t paddedFB = (fcB + 3u) & ~3u;

    // Vertices and planes of B in the frame of A.
    float bx[kMaxV];
    float by[kMaxV];
    float bz[kMaxV];
    float bnx[kMaxF];
    float bny[kMaxF];
    float bnz[kMaxF];
    float bnd[kMaxF];
    {
        simd::Float4 m[3][3];
        simd::Float4 o[3];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                m[i][j] = simd::splat(r[i][j]);
            }
            o[i] = simd::splat(origin[i]);
        }
        for (uint32_t i = 0; i < paddedVB; i += 4) {
            const simd::Float4 x = simd::load4(&satB.vertexX[i]);
            const simd::Float4 y = simd::load4(&satB.vertexY[i]);
            const simd::Float4 z = simd::load4(&satB.vertexZ[i]);
            simd::store4(&bx[i], ((m[0][0] * x + m[0][1] * y) + m[0][2] * z) + o[0]);
            simd::store4(&by[i], ((m[1][0] * x + m[1][1] * y) + m[1][2] * z) + o[1]);
            simd::store4(&bz[i], ((m[2][0] * x + m[2][1] * y) + m[2][2] * z) + o[2]);
        }
        for (uint32_t i = 0; i < paddedFB; i += 4) {
            const simd::Float4 x = simd::load4(&satB.planeX[i]);
            const simd::Float4 y = simd::load4(&satB.planeY[i]);
            const simd::Float4 z = simd::load4(&satB.planeZ[i]);
            const simd::Float4 nx = (m[0][0] * x + m[0][1] * y) + m[0][2] * z;
            const simd::Float4 ny = (m[1][0] * x + m[1][1] * y) + m[1][2] * z;
            const simd::Float4 nz = (m[2][0] * x + m[2][1] * y) + m[2][2] * z;
            simd::store4(&bnx[i], nx);
            simd::store4(&bny[i], ny);
            simd::store4(&bnz[i], nz);
            simd::store4(&bnd[i], simd::load4(&satB.planeD[i]) + ((nx * o[0] + ny * o[1]) + nz * o[2]));
        }
    }
    const cyskalyr::Vec3 centerA = satA.center;
    const cyskalyr::Vec3 centerB = toFrameA(satB.center);

    // dot(n, vertex) over padded structure-of-arrays vertices: every lane, to reduce with min or max.
    auto projections = [](const float* x, const float* y, const float* z, uint32_t padded, const cyskalyr::Vec3& n,
                          simd::Float4& outMin, simd::Float4& outMax) noexcept {
        const simd::Float4 nx = simd::splat(n.x);
        const simd::Float4 ny = simd::splat(n.y);
        const simd::Float4 nz = simd::splat(n.z);
        simd::Float4 lo = simd::splat(std::numeric_limits<float>::max());
        simd::Float4 hi = simd::splat(-std::numeric_limits<float>::max());
        for (uint32_t i = 0; i < padded; i += 4) {
            const simd::Float4 d = (simd::load4(&x[i]) * nx + simd::load4(&y[i]) * ny) + simd::load4(&z[i]) * nz;
            lo = (simd::min)(lo, d);
            hi = (simd::max)(hi, d);
        }
        outMin = lo;
        outMax = hi;
    };
    auto lowest = [](simd::Float4 v) noexcept {
        float l[4];
        simd::store4(l, v);
        return (cyskalyr::min)((cyskalyr::min)(l[0], l[1]), (cyskalyr::min)(l[2], l[3]));
    };
    auto highest = [](simd::Float4 v) noexcept {
        float l[4];
        simd::store4(l, v);
        return (cyskalyr::max)((cyskalyr::max)(l[0], l[1]), (cyskalyr::max)(l[2], l[3]));
    };
    auto minOverB = [&](const cyskalyr::Vec3& n) noexcept {
        simd::Float4 lo, hi;
        projections(bx, by, bz, paddedVB, n, lo, hi);
        return lowest(lo);
    };
    auto minOverA = [&](const cyskalyr::Vec3& n) noexcept {
        simd::Float4 lo, hi;
        projections(satA.vertexX.data(), satA.vertexY.data(), satA.vertexZ.data(), paddedVA, n, lo, hi);
        return lowest(lo);
    };
    auto maxOverA = [&](const cyskalyr::Vec3& n) noexcept {
        simd::Float4 lo, hi;
        projections(satA.vertexX.data(), satA.vertexY.data(), satA.vertexZ.data(), paddedVA, n, lo, hi);
        return highest(hi);
    };

    // Faces. The separation along a face normal of A is the lowest vertex of B over that face. It is at most
    // the height of the centre of B less the inner radius of B, so a face whose bound is under the best
    // separation found so far can neither beat it nor separate the hulls: only the few faces turned to the other
    // hull get the full projection.
    float best = kLowest;
    uint32_t bestFace = 0; // 0 .. fcA - 1: a face of A; fcA ..: a face of B
    {
        float height[kMaxF];
        const simd::Float4 cx = simd::splat(centerB.x);
        const simd::Float4 cy = simd::splat(centerB.y);
        const simd::Float4 cz = simd::splat(centerB.z);
        for (uint32_t i = 0; i < paddedFA; i += 4) {
            const simd::Float4 h = ((simd::load4(&satA.planeX[i]) * cx + simd::load4(&satA.planeY[i]) * cy) + simd::load4(&satA.planeZ[i]) * cz)
                - simd::load4(&satA.planeD[i]);
            simd::store4(&height[i], h);
        }
        uint32_t first = 0;
        for (uint32_t f = 1; f < fcA; ++f) {
            if (height[f] > height[first]) first = f;
        }
        for (uint32_t k = 0; k < fcA; ++k) {
            // The face the centre of B is highest over first, then the others in order.
            const uint32_t f = (k == 0) ? first : ((k <= first) ? k - 1 : k);
            if (k != 0 && height[f] - satB.innerRadius <= best) continue;
            const cyskalyr::Vec3 n{satA.planeX[f], satA.planeY[f], satA.planeZ[f]};
            const float sep = minOverB(n) - satA.planeD[f];
            if (sep > specDist) {
                separating = rotA * n;
                return 0;
            }
            if (sep > best) {
                best = sep;
                bestFace = f;
            }
        }
    }
    {
        float height[kMaxF];
        const simd::Float4 cx = simd::splat(centerA.x);
        const simd::Float4 cy = simd::splat(centerA.y);
        const simd::Float4 cz = simd::splat(centerA.z);
        for (uint32_t i = 0; i < paddedFB; i += 4) {
            const simd::Float4 h = ((simd::load4(&bnx[i]) * cx + simd::load4(&bny[i]) * cy) + simd::load4(&bnz[i]) * cz) - simd::load4(&bnd[i]);
            simd::store4(&height[i], h);
        }
        uint32_t first = 0;
        for (uint32_t f = 1; f < fcB; ++f) {
            if (height[f] > height[first]) first = f;
        }
        for (uint32_t k = 0; k < fcB; ++k) {
            const uint32_t f = (k == 0) ? first : ((k <= first) ? k - 1 : k);
            if (height[f] - satA.innerRadius <= best) continue;
            const cyskalyr::Vec3 n{bnx[f], bny[f], bnz[f]};
            const float sep = minOverA(n) - bnd[f];
            if (sep > specDist) {
                separating = rotA * (-n);
                return 0;
            }
            if (sep > best + 1e-3f) { // cm
                best = sep;
                bestFace = fcA + f;
            }
        }
    }

    // The best face as a plane turned from A toward B: A is under it (up to the overlap), B over it.
    const bool refIsA = bestFace < fcA;
    cyskalyr::Vec3 planeN;
    float planeD;
    if (refIsA) {
        planeN = {satA.planeX[bestFace], satA.planeY[bestFace], satA.planeZ[bestFace]};
        planeD = satA.planeD[bestFace];
    } else {
        const uint32_t f = bestFace - fcA;
        planeN = {-bnx[f], -bny[f], -bnz[f]};
        planeD = -bnd[f];
    }
    float heightA[kMaxV];
    float heightB[kMaxV];
    {
        const simd::Float4 nx = simd::splat(planeN.x);
        const simd::Float4 ny = simd::splat(planeN.y);
        const simd::Float4 nz = simd::splat(planeN.z);
        const simd::Float4 nd = simd::splat(planeD);
        for (uint32_t i = 0; i < paddedVA; i += 4) {
            simd::store4(&heightA[i], ((simd::load4(&satA.vertexX[i]) * nx + simd::load4(&satA.vertexY[i]) * ny) + simd::load4(&satA.vertexZ[i]) * nz) - nd);
        }
        for (uint32_t i = 0; i < paddedVB; i += 4) {
            simd::store4(&heightB[i], ((simd::load4(&bx[i]) * nx + simd::load4(&by[i]) * ny) + simd::load4(&bz[i]) * nz) - nd);
        }
    }

    // Edges. When the best axis of two hulls is a cross product of edges, their closest points lie on those two
    // edges, no farther apart than the overlap along any other axis (or than the distance of the hulls). Seen
    // from the plane of the best face, which has A under it and B over it up to the overlap, both edges then
    // reach within `margin` of the side of the other hull. The other edges are not looked at.
    constexpr uint32_t kMaxNear = 64;
    const float bestFaceSep = best;
    const float margin = (cyskalyr::max)(specDist, -best) + 1e-3f; // cm
    // With a face of A: heightA <= 0 and heightB >= best. With a face of B: heightB >= 0 and heightA <= -best.
    const float lowestA = refIsA ? ((cyskalyr::min)(best, 0.0f) - margin) : -margin;
    const float highestB = refIsA ? margin : ((cyskalyr::max)(-best, 0.0f) + margin);
    uint16_t nearListA[ConvexHullShape::kSatMaxEdges];
    uint16_t nearListB[ConvexHullShape::kSatMaxEdges];
    uint32_t nearCountA = 0;
    uint32_t nearCountB = 0;
    {
        // Written every time, kept when the edge is near: no branch on the outcome.
        const ConvexHullShape::Edge* edges = satA.edges.data();
        const uint32_t count = static_cast<uint32_t>(satA.edges.size());
        for (uint32_t e = 0; e < count; ++e) {
            nearListA[nearCountA] = static_cast<uint16_t>(e);
            nearCountA += ((cyskalyr::max)(heightA[edges[e].v0], heightA[edges[e].v1]) >= lowestA) ? 1u : 0u;
        }
    }
    {
        const ConvexHullShape::Edge* edges = satB.edges.data();
        const uint32_t count = static_cast<uint32_t>(satB.edges.size());
        for (uint32_t e = 0; e < count; ++e) {
            nearListB[nearCountB] = static_cast<uint16_t>(e);
            nearCountB += ((cyskalyr::min)(heightB[edges[e].v0], heightB[edges[e].v1]) <= highestB) ? 1u : 0u;
        }
    }
    if (nearCountA > kMaxNear || nearCountB > kMaxNear) return -1;

    // The near edges of B as a structure of arrays: direction and normals of the two faces, padded to a multiple
    // of four with null edges, which pass no test.
    float dirBx[kMaxNear];
    float dirBy[kMaxNear];
    float dirBz[kMaxNear];
    float n0Bx[kMaxNear];
    float n0By[kMaxNear];
    float n0Bz[kMaxNear];
    float n1Bx[kMaxNear];
    float n1By[kMaxNear];
    float n1Bz[kMaxNear];
    for (uint32_t i = 0; i < nearCountB; ++i) {
        const ConvexHullShape::Edge& edge = satB.edges[nearListB[i]];
        dirBx[i] = bx[edge.v1] - bx[edge.v0];
        dirBy[i] = by[edge.v1] - by[edge.v0];
        dirBz[i] = bz[edge.v1] - bz[edge.v0];
        n0Bx[i] = bnx[edge.f0];
        n0By[i] = bny[edge.f0];
        n0Bz[i] = bnz[edge.f0];
        n1Bx[i] = bnx[edge.f1];
        n1By[i] = bny[edge.f1];
        n1Bz[i] = bnz[edge.f1];
    }
    for (uint32_t i = nearCountB; i < ((nearCountB + 3u) & ~3u); ++i) {
        dirBx[i] = dirBy[i] = dirBz[i] = 0.0f;
        n0Bx[i] = n0By[i] = n0Bz[i] = 0.0f;
        n1Bx[i] = n1By[i] = n1Bz[i] = 0.0f;
    }

    bool edgeFound = false;
    float edgeSep = kLowest;
    uint32_t edgeA = 0; // in the edges of A
    uint32_t edgeB = 0; // in the edges of B
    cyskalyr::Vec3 edgeAxis{};
    const simd::Float4 zero = simd::zero();
    const simd::Float4 one = simd::splat(1.0f);
    for (uint32_t ia = 0; ia < nearCountA; ++ia) {
        const ConvexHullShape::Edge& ea = satA.edges[nearListA[ia]];
        const cyskalyr::Vec3 pointA = hullA.vertices()[ea.v0];
        const cyskalyr::Vec3 dirA = hullA.vertices()[ea.v1] - pointA;
        const float dirSqA = cyskalyr::lengthSquared(dirA);
        const simd::Float4 dax = simd::splat(dirA.x);
        const simd::Float4 day = simd::splat(dirA.y);
        const simd::Float4 daz = simd::splat(dirA.z);
        const simd::Float4 a0x = simd::splat(satA.planeX[ea.f0]);
        const simd::Float4 a0y = simd::splat(satA.planeY[ea.f0]);
        const simd::Float4 a0z = simd::splat(satA.planeZ[ea.f0]);
        const simd::Float4 a1x = simd::splat(satA.planeX[ea.f1]);
        const simd::Float4 a1y = simd::splat(satA.planeY[ea.f1]);
        const simd::Float4 a1z = simd::splat(satA.planeZ[ea.f1]);
        for (uint32_t ib = 0; ib < nearCountB; ib += 4) {
            // The two edges make a face of the Minkowski difference when the arc between the normals of the
            // faces of one crosses the arc between the opposite normals of the faces of the other. Four edges
            // of B at a time; few pairs pass.
            const simd::Float4 dbx = simd::load4(&dirBx[ib]);
            const simd::Float4 dby = simd::load4(&dirBy[ib]);
            const simd::Float4 dbz = simd::load4(&dirBz[ib]);
            const simd::Float4 cba = (simd::load4(&n0Bx[ib]) * dax + simd::load4(&n0By[ib]) * day) + simd::load4(&n0Bz[ib]) * daz;
            const simd::Float4 dba = (simd::load4(&n1Bx[ib]) * dax + simd::load4(&n1By[ib]) * day) + simd::load4(&n1Bz[ib]) * daz;
            const simd::Float4 adc = (dbx * a0x + dby * a0y) + dbz * a0z;
            const simd::Float4 bdc = (dbx * a1x + dby * a1y) + dbz * a1z;
            const simd::Mask4 crossing = simd::cmpLt(cba * dba, zero) & simd::cmpLt(adc * bdc, zero) & simd::cmpLt(cba * bdc, zero);
            if (!simd::anyTrue(crossing)) continue;
            float lanes[4];
            simd::store4(lanes, simd::select(crossing, one, zero));
            for (uint32_t lane = 0; lane < 4; ++lane) {
                if (lanes[lane] == 0.0f) continue;
                const uint32_t k = ib + lane;
                const cyskalyr::Vec3 dirB{dirBx[k], dirBy[k], dirBz[k]};
                cyskalyr::Vec3 axis = cyskalyr::cross(dirA, dirB);
                const float lenSq = cyskalyr::lengthSquared(axis);
                if (lenSq <= 1e-6f * dirSqA * cyskalyr::lengthSquared(dirB)) continue;
                axis = axis * (1.0f / cyskalyr::sqrt(lenSq));
                if (cyskalyr::dot(axis, pointA - centerA) < 0.0f) axis = -axis; // away from A
                // The gap between the two edges along the axis bounds the separation from above: the hulls
                // reach at least as far as their edges.
                const uint32_t vb = satB.edges[nearListB[k]].v0;
                const float bound = cyskalyr::dot(axis, cyskalyr::Vec3{bx[vb], by[vb], bz[vb]} - pointA);
                if (bound <= (cyskalyr::max)(edgeSep, bestFaceSep)) continue;
                // The separation itself, from the full projections: right whatever the rounding of the tests
                // above, which only chose the axis.
                const float sep = minOverB(axis) - maxOverA(axis);
                if (sep > specDist) {
                    separating = rotA * axis;
                    return 0;
                }
                if (sep > edgeSep) {
                    edgeFound = true;
                    edgeSep = sep;
                    edgeA = nearListA[ia];
                    edgeB = nearListB[k];
                    edgeAxis = axis;
                }
            }
        }
    }

    // Points are given in the frame of A.
    auto push = [&](ContactManifold& m, const cyskalyr::Vec3& onA, const cyskalyr::Vec3& onB, float sep, uint32_t fid) noexcept {
        const cyskalyr::Vec3 rel = onB - origin;
        ContactPoint cp{};
        cp.localPointA = onA;
        cp.localPointB = {
            (r[0][0] * rel.x + r[1][0] * rel.y) + r[2][0] * rel.z,
            (r[0][1] * rel.x + r[1][1] * rel.y) + r[2][1] * rel.z,
            (r[0][2] * rel.x + r[1][2] * rel.y) + r[2][2] * rel.z,
        };
        cp.worldPointA = tfA.translation + rotA * onA;
        cp.worldPointB = tfA.translation + rotA * onB;
        cp.separation = sep;
        cp.featureId = fid;
        m.addPoint(cp);
    };
    // The closest points of the two edges; false when they are farther apart than `reach`.
    auto edgeContact = [&](ContactManifold& m, float reach) noexcept {
        const ConvexHullShape::Edge& ea = satA.edges[edgeA];
        const ConvexHullShape::Edge& eb = satB.edges[edgeB];
        cyskalyr::Vec3 onA, onB;
        closestPointsOnSegments(
            hullA.vertices()[ea.v0], hullA.vertices()[ea.v1], cyskalyr::Vec3{bx[eb.v0], by[eb.v0], bz[eb.v0]},
            cyskalyr::Vec3{bx[eb.v1], by[eb.v1], bz[eb.v1]}, onA, onB);
        m.pointCount = 0;
        if (cyskalyr::lengthSquared(onB - onA) > reach * reach) return false;
        m.normal = fpm::normalizeOr(rotA * edgeAxis, cyskalyr::Vec3::unitZ(), 1e-6f);
        push(m, onA, onB, cyskalyr::dot(onB - onA, edgeAxis), makeFeature(kFeatEdge, 0, edgeA * 381u + edgeB));
        return true;
    };
    auto facePolygonOfB = [&](uint32_t faceIdx, ClipVert* outPoly) noexcept -> int {
        const ConvexFace& face = hullB.faces()[faceIdx];
        if (face.indexCount < 3) return 0;
        const uint32_t total = face.indexCount;
        const uint32_t cnt = (std::min)(total, static_cast<uint32_t>(kMaxFaceVerts));
        for (uint32_t k = 0; k < cnt; ++k) {
            const uint32_t src = (total <= static_cast<uint32_t>(kMaxFaceVerts))
                ? k
                : static_cast<uint32_t>((static_cast<uint64_t>(k) * total) / static_cast<uint64_t>(cnt));
            const uint32_t vi = hullB.faceIndices()[face.firstIndex + src];
            outPoly[k] = {cyskalyr::Vec3{bx[vi], by[vi], bz[vi]}, clipVertexId(k)};
        }
        return static_cast<int>(cnt);
    };

    // Face manifold: the incident face, the face of the other hull most turned against `toward` (a direction from
    // A toward B), clipped by the sides of the reference face. Separations are measured from the reference face.
    ContactManifold m{};
    ClipVert refPoly[kMaxFaceVerts];
    ClipVert incPoly[kMaxFaceVerts];
    ClipVert bufA[kMaxClipVerts];
    ClipVert bufB[kMaxClipVerts];
    auto faceManifold = [&](bool refOnA, uint32_t refFace, const cyskalyr::Vec3& toward) noexcept {
        const ClipVert* res = nullptr;
        m.pointCount = 0;
        if (refOnA) {
            const cyskalyr::Vec3 n{satA.planeX[refFace], satA.planeY[refFace], satA.planeZ[refFace]};
            const float d = satA.planeD[refFace];
            m.normal = fpm::normalizeOr(rotA * n, cyskalyr::Vec3::unitZ(), 1e-6f);
            uint32_t incFace = 0;
            float incDot = std::numeric_limits<float>::max();
            for (uint32_t f = 0; f < fcB; ++f) {
                const float along = (bnx[f] * toward.x + bny[f] * toward.y) + bnz[f] * toward.z;
                if (along < incDot) {
                    incDot = along;
                    incFace = f;
                }
            }
            const int refCnt = hullFacePolygon(hullA, refFace, refPoly);
            const int incCnt = facePolygonOfB(incFace, incPoly);
            const int resCnt = (refCnt >= 3 && incCnt >= 3) ? clipAgainstReference(refPoly, refCnt, n, incPoly, incCnt, bufA, bufB, &res) : 0;
            const uint32_t faces = (fold6(refFace) << 6) | fold6(incFace);
            for (int k = 0; k < resCnt; ++k) {
                const float sep = cyskalyr::dot(n, res[k].p) - d;
                if (sep > specDist) continue;
                push(m, res[k].p - n * sep, res[k].p, sep, makeFeature(kFeatPolyRefA, faces, res[k].id));
            }
        } else {
            // Outward normal of the face of B: from B toward A.
            const cyskalyr::Vec3 n{bnx[refFace], bny[refFace], bnz[refFace]};
            const float d = bnd[refFace];
            m.normal = fpm::normalizeOr(rotA * (-n), cyskalyr::Vec3::unitZ(), 1e-6f);
            uint32_t incFace = 0;
            float incDot = kLowest;
            for (uint32_t f = 0; f < fcA; ++f) {
                const float along = (satA.planeX[f] * toward.x + satA.planeY[f] * toward.y) + satA.planeZ[f] * toward.z;
                if (along > incDot) {
                    incDot = along;
                    incFace = f;
                }
            }
            const int refCnt = facePolygonOfB(refFace, refPoly);
            const int incCnt = hullFacePolygon(hullA, incFace, incPoly);
            const int resCnt = (refCnt >= 3 && incCnt >= 3) ? clipAgainstReference(refPoly, refCnt, n, incPoly, incCnt, bufA, bufB, &res) : 0;
            const uint32_t faces = (fold6(refFace) << 6) | fold6(incFace);
            for (int k = 0; k < resCnt; ++k) {
                const float sep = cyskalyr::dot(n, res[k].p) - d;
                if (sep > specDist) continue;
                push(m, res[k].p, res[k].p - n * sep, sep, makeFeature(kFeatPolyRefB, faces, res[k].id));
            }
        }
    };

    // A contact is returned only when two points of the shapes witness it. The edges are looked at within a
    // reach that supposes the shapes no farther apart than the speculative distance, or than their overlap: an
    // axis left out could have separated shapes that are in truth farther apart. A point of a face manifold
    // lies on one shape, straight over or under a point of the reference face of the other, at the distance
    // of its separation; the two points of an edge contact are on the shapes too. When none is within that
    // reach, the general path decides. A contact is thus never returned for shapes more than the speculative
    // distance apart, which keeps the shortcuts taken before this test (pair cache, oriented bounds) without
    // effect on the result.
    const float witnessReach = (cyskalyr::max)(specDist, -(cyskalyr::max)(bestFaceSep, edgeFound ? edgeSep : bestFaceSep)) + 1e-3f; // cm
    auto witnessed = [&]() noexcept {
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            if (cyskalyr::abs(m.points[i].separation) <= witnessReach) return true;
        }
        return false;
    };

    if (!(edgeFound && edgeSep > bestFaceSep)) {
        // A face is the best axis: the place of the contact, unless the two faces do not overlap seen along the
        // axis. The hulls then face each other by a vertex or an edge, which the general path measures exactly.
        faceManifold(refIsA, refIsA ? bestFace : bestFace - fcA, planeN);
        if (!witnessed()) return -1;
        out = m;
        return 1;
    }
    // A cross product of edges is the best axis. As the general path does with the direction of a contact: the
    // face of either hull most turned along it carries the manifold when it is within 45 degrees, which keeps
    // the same face from one step to the next while the hulls rock between that face and its edge. Else, or
    // when the faces do not overlap, the single point of the two edges.
    {
        constexpr float kMinAlign = 0.7f;
        constexpr float kRefBias = 0.02f;
        uint32_t faceOfA = 0;
        float alignA = kLowest;
        for (uint32_t f = 0; f < fcA; ++f) {
            const float along = (satA.planeX[f] * edgeAxis.x + satA.planeY[f] * edgeAxis.y) + satA.planeZ[f] * edgeAxis.z;
            if (along > alignA) {
                alignA = along;
                faceOfA = f;
            }
        }
        uint32_t faceOfB = 0;
        float alignB = kLowest;
        for (uint32_t f = 0; f < fcB; ++f) {
            const float along = -((bnx[f] * edgeAxis.x + bny[f] * edgeAxis.y) + bnz[f] * edgeAxis.z);
            if (along > alignB) {
                alignB = along;
                faceOfB = f;
            }
        }
        const bool refOnA = alignA + kRefBias >= alignB;
        if ((refOnA ? alignA : alignB) >= kMinAlign) {
            faceManifold(refOnA, refOnA ? faceOfA : faceOfB, edgeAxis);
        }
        if (!witnessed() && !edgeContact(m, witnessReach)) return -1;
    }
    out = m;
    return 1;
}

bool collideConvexPair(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    ContactManifold& out,
    uint32_t* pairCache = nullptr,
    bool* localPointsSet = nullptr) noexcept {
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
        if (localPointsSet != nullptr) *localPointsSet = true;
        return collideBoxBox(static_cast<const BoxShape&>(shapeA), tfA,
                             static_cast<const BoxShape&>(shapeB), tfB, specDist, out, pairCache);
    }
    if (tA == ShapeType::Box && tB == ShapeType::Capsule) {
        if (localPointsSet != nullptr) *localPointsSet = true;
        return collideBoxCapsule(static_cast<const BoxShape&>(shapeA), tfA,
                                 static_cast<const CapsuleShape&>(shapeB), tfB, specDist, out);
    }
    if (tA == ShapeType::Capsule && tB == ShapeType::Box) {
        if (localPointsSet != nullptr) *localPointsSet = true;
        if (collideBoxCapsule(static_cast<const BoxShape&>(shapeB), tfB,
                              static_cast<const CapsuleShape&>(shapeA), tfA, specDist, out)) {
            flipManifold(out);
            return true;
        }
        return false;
    }
    ConvexView va{};
    va.shape = &shapeA;
    va.tf = tfA;
    ConvexView vb{};
    vb.shape = &shapeB;
    vb.tf = tfB;
    if (pairCache != nullptr && (*pairCache & kCacheDirection) != 0u) {
        // The direction that separated the pair last time: when the supports of the two shapes along it are still
        // clearly more than specDist apart, so are the shapes, and GJK (whose distance is never below the true
        // one) would find no contact. The margin is far above the rounding of the two projections.
        const cyskalyr::Vec3 n = decodeDirection(*pairCache);
        const GjkConvex coreA = va.core();
        const GjkConvex coreB = vb.core();
        const float reachA = cyskalyr::dot(n, coreA.support(n));
        const float reachB = cyskalyr::dot(n, coreB.support(-n));
        const float gap = (reachB - reachA) - (coreA.radius + coreB.radius);
        if (gap > specDist + 0.01f + 1e-5f * (cyskalyr::abs(reachA) + cyskalyr::abs(reachB))) {
            return false;
        }
    }
    if (orientedBoundsApart(shapeA, tfA, shapeB, tfB, specDist)) {
        return false;
    }
    cyskalyr::Vec3 separating = cyskalyr::Vec3::zero();
    if (tA == ShapeType::ConvexHull && tB == ShapeType::ConvexHull) {
        const auto& hullA = static_cast<const ConvexHullShape&>(shapeA);
        const auto& hullB = static_cast<const ConvexHullShape&>(shapeB);
        const ConvexHullShape::SatData* satA = hullA.satData();
        const ConvexHullShape::SatData* satB = hullB.satData();
        if (satA != nullptr && satB != nullptr) {
            const int result = collideHullHull(hullA, *satA, tfA, hullB, *satB, tfB, specDist, out, separating);
            if (result >= 0) {
                if (pairCache != nullptr) {
                    *pairCache = (result == 1) ? 0u : encodeDirection(separating);
                }
                if (result == 1 && localPointsSet != nullptr) *localPointsSet = true;
                return result == 1;
            }
        }
    }
    const bool hit = collideConvexGeneral(va, vb, specDist, false, out, pairCache != nullptr ? &separating : nullptr);
    if (pairCache != nullptr) {
        *pairCache = hit ? 0u : encodeDirection(separating);
    }
    return hit;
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
    m.normal = fpm::normalizeOr(cyskalyr::transformDirection(tfBox, bestAxis), cyskalyr::Vec3::unitZ(), 1e-6f);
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

// Dedicated SAT hull-triangle (computed in the hull frame) with face clipping, as for a box. The axes are the
// plane of the triangle, the faces of the hull, and the cross products of the edges that come close to each
// other: the closest points of two penetrating polytopes whose best axis is such a cross product lie on those
// two edges, no farther apart than the overlap along any other axis. Returns 1 for a contact, 0 for none and -1
// when the caller must take the general path: the shapes face each other by a vertex or an edge that no axis of
// the test describes.
int collideHullTriangle(
    const ConvexHullShape& hull,
    const ConvexHullShape::SatData& sat,
    const cyskalyr::RigidTransform& tfHull,
    const cyskalyr::Vec3 w[3],
    float specDist,
    ContactManifold& out) noexcept {
    namespace simd = cyskalyr::simd;
    const cyskalyr::Mat3 rot = cyskalyr::Mat3::fromQuat(tfHull.rotation);
    cyskalyr::Vec3 t[3];
    for (int k = 0; k < 3; ++k) {
        const cyskalyr::Vec3 rel = w[k] - tfHull.translation;
        t[k] = {cyskalyr::dot(rel, rot[0]), cyskalyr::dot(rel, rot[1]), cyskalyr::dot(rel, rot[2])};
    }
    cyskalyr::Vec3 triN = cyskalyr::cross(t[1] - t[0], t[2] - t[0]);
    const float triNLenSq = cyskalyr::lengthSquared(triN);
    if (triNLenSq <= 1e-4f) { // cm^4
        return 0;
    }
    triN = triN * (1.0f / cyskalyr::sqrt(triNLenSq));

    const uint32_t vc = sat.vertexCount;
    const uint32_t fc = sat.faceCount;
    const uint32_t paddedV = (vc + 3u) & ~3u;
    const uint32_t paddedF = (fc + 3u) & ~3u;

    // Axis 0: plane of the triangle. vertexPlane[i] is the height of vertex i over it.
    float vertexPlane[ConvexHullShape::kSatMaxVertices];
    {
        const simd::Float4 nx = simd::splat(triN.x);
        const simd::Float4 ny = simd::splat(triN.y);
        const simd::Float4 nz = simd::splat(triN.z);
        const simd::Float4 off = simd::splat(cyskalyr::dot(triN, t[0]));
        for (uint32_t i = 0; i < paddedV; i += 4) {
            const simd::Float4 d = ((simd::load4(&sat.vertexX[i]) * nx + simd::load4(&sat.vertexY[i]) * ny) + simd::load4(&sat.vertexZ[i]) * nz) - off;
            simd::store4(&vertexPlane[i], d);
        }
    }
    float minD = vertexPlane[0];
    float maxD = vertexPlane[0];
    for (uint32_t i = 1; i < vc; ++i) {
        minD = (cyskalyr::min)(minD, vertexPlane[i]);
        maxD = (cyskalyr::max)(maxD, vertexPlane[i]);
    }
    // From the hull toward the triangle: the hull is over the triangle (minD) or under it (-maxD).
    const cyskalyr::Vec3 planeAxis = (minD >= -maxD) ? -triN : triN;
    const float planeSep = (cyskalyr::max)(minD, -maxD);
    if (planeSep > specDist) return 0;

    // Axes 1..: faces of the hull. facePlane[k][f] is the height of vertex k of the triangle over face f.
    // triEdgeOut[k] is how far edge k of the triangle (vertices k and k + 1) lies outside the faces of the hull: the
    // largest, over the faces, of the height of its lower end.
    float facePlane[3][ConvexHullShape::kSatMaxFaces];
    float faceSep[ConvexHullShape::kSatMaxFaces];
    float triEdgeOut[3];
    {
        simd::Float4 edgeOut[3] = {
            simd::splat(-std::numeric_limits<float>::max()),
            simd::splat(-std::numeric_limits<float>::max()),
            simd::splat(-std::numeric_limits<float>::max()),
        };
        simd::Float4 tx[3];
        simd::Float4 ty[3];
        simd::Float4 tz[3];
        for (int k = 0; k < 3; ++k) {
            tx[k] = simd::splat(t[k].x);
            ty[k] = simd::splat(t[k].y);
            tz[k] = simd::splat(t[k].z);
        }
        for (uint32_t i = 0; i < paddedF; i += 4) {
            const simd::Float4 nx = simd::load4(&sat.planeX[i]);
            const simd::Float4 ny = simd::load4(&sat.planeY[i]);
            const simd::Float4 nz = simd::load4(&sat.planeZ[i]);
            const simd::Float4 nd = simd::load4(&sat.planeD[i]);
            const simd::Float4 p0 = ((nx * tx[0] + ny * ty[0]) + nz * tz[0]) - nd;
            const simd::Float4 p1 = ((nx * tx[1] + ny * ty[1]) + nz * tz[1]) - nd;
            const simd::Float4 p2 = ((nx * tx[2] + ny * ty[2]) + nz * tz[2]) - nd;
            simd::store4(&facePlane[0][i], p0);
            simd::store4(&facePlane[1][i], p1);
            simd::store4(&facePlane[2][i], p2);
            const simd::Float4 m01 = (simd::min)(p0, p1);
            const simd::Float4 m12 = (simd::min)(p1, p2);
            simd::store4(&faceSep[i], (simd::min)(m01, p2));
            edgeOut[0] = (simd::max)(edgeOut[0], m01);
            edgeOut[1] = (simd::max)(edgeOut[1], m12);
            edgeOut[2] = (simd::max)(edgeOut[2], (simd::min)(p2, p0));
        }
        for (int k = 0; k < 3; ++k) {
            float lanes[4];
            simd::store4(lanes, edgeOut[k]);
            triEdgeOut[k] = (cyskalyr::max)((cyskalyr::max)(lanes[0], lanes[1]), (cyskalyr::max)(lanes[2], lanes[3]));
        }
    }
    uint32_t hullFace = 0;
    for (uint32_t f = 1; f < fc; ++f) {
        if (faceSep[f] > faceSep[hullFace]) hullFace = f;
    }
    const float hullFaceSep = faceSep[hullFace];
    if (hullFaceSep > specDist) return 0;
    const float bestFaceSep = (cyskalyr::max)(planeSep, hullFaceSep);

    // Cross products of an edge of the hull and an edge of the triangle. Only the pairs that make a face of the
    // Minkowski difference matter: the direction where the hull rests on its edge (between the normals of the two
    // faces of that edge) and the triangle on its own (perpendicular to it, on its outer side). Two prunings come
    // first: an edge of the triangle must come within `margin` of the hull (it is dropped when it lies farther
    // than that outside one face), and an edge of the hull within `margin` of the plane of the triangle, since
    // the closest points of the two shapes lie on the two edges, no farther apart than the overlap along any
    // other axis.
    const float margin = (cyskalyr::max)(specDist, -bestFaceSep) + 1e-3f; // cm
    bool edgeFound = false;
    float edgeSep = -std::numeric_limits<float>::max();
    uint32_t edgeIdx = 0;
    uint32_t edgeHull = 0;
    int edgeTri = 0;
    cyskalyr::Vec3 edgeAxis{};
    // vertexSide: bit 0 for a vertex more than margin over the plane of the triangle, bit 1 for one more than
    // margin under it. faceTurn: 1 or 2 with the sign of dot(face normal, edge of the triangle), 0 for zero.
    uint8_t vertexSide[ConvexHullShape::kSatMaxVertices];
    uint8_t faceTurn[ConvexHullShape::kSatMaxFaces];
    bool sidesKnown = false;
    for (int k = 0; k < 3; ++k) {
        if (triEdgeOut[k] > margin) continue;
        if (!sidesKnown) {
            sidesKnown = true;
            for (uint32_t i = 0; i < vc; ++i) {
                vertexSide[i] = static_cast<uint8_t>((vertexPlane[i] > margin ? 1u : 0u) | (vertexPlane[i] < -margin ? 2u : 0u));
            }
        }
        const float* pa = facePlane[k];
        const float* pb = facePlane[(k + 1) % 3];
        for (uint32_t f = 0; f < fc; ++f) {
            const float turn = pb[f] - pa[f];
            faceTurn[f] = static_cast<uint8_t>((turn < 0.0f ? 1u : 0u) | (turn > 0.0f ? 2u : 0u));
        }

        const cyskalyr::Vec3 triEdge = t[(k + 1) % 3] - t[k];
        const float triEdgeSq = cyskalyr::lengthSquared(triEdge);
        const cyskalyr::Vec3 outward = cyskalyr::cross(triEdge, triN); // in the plane, away from the triangle
        for (size_t e = 0; e < sat.edges.size(); ++e) {
            const ConvexHullShape::Edge& edge = sat.edges[e];
            // The edge of the hull must come near the plane, and dot(face normal, triEdge) must change sign
            // between its two faces: a direction between the two normals is then perpendicular to the edge of
            // the triangle.
            if (((vertexSide[edge.v0] & vertexSide[edge.v1]) != 0u) | ((faceTurn[edge.f0] | faceTurn[edge.f1]) != 3u)) continue;
            const float w0 = cyskalyr::abs(pb[edge.f1] - pa[edge.f1]);
            const float w1 = cyskalyr::abs(pb[edge.f0] - pa[edge.f0]);
            const cyskalyr::Vec3 between{
                w0 * sat.planeX[edge.f0] + w1 * sat.planeX[edge.f1],
                w0 * sat.planeY[edge.f0] + w1 * sat.planeY[edge.f1],
                w0 * sat.planeZ[edge.f0] + w1 * sat.planeZ[edge.f1],
            };
            // The triangle rests on its edge for the directions on the outer side of that edge only.
            if (!(cyskalyr::dot(between, outward) < 0.0f)) continue;
            const cyskalyr::Vec3 hullEdge = hull.vertices()[edge.v1] - hull.vertices()[edge.v0];
            cyskalyr::Vec3 ax = cyskalyr::cross(hullEdge, triEdge);
            const float lenSq = cyskalyr::lengthSquared(ax);
            if (lenSq <= 1e-6f * cyskalyr::lengthSquared(hullEdge) * triEdgeSq) continue;
            ax = ax * (1.0f / cyskalyr::sqrt(lenSq));
            if (cyskalyr::dot(ax, between) < 0.0f) ax = -ax; // from the hull toward the triangle
            // The separation along the axis from the full projections: right whatever the rounding of the tests
            // above, which only chose the axis.
            float hullMin = 0.0f;
            float hullMax = 0.0f;
            hullProjection(sat, ax, hullMin, hullMax);
            const float sep = (cyskalyr::min)(cyskalyr::dot(ax, t[0]), (cyskalyr::min)(cyskalyr::dot(ax, t[1]), cyskalyr::dot(ax, t[2]))) - hullMax;
            if (sep > specDist) return 0;
            if (sep > edgeSep) {
                edgeFound = true;
                edgeSep = sep;
                edgeIdx = static_cast<uint32_t>(e) * 3u + static_cast<uint32_t>(k);
                edgeHull = static_cast<uint32_t>(e);
                edgeTri = k;
                edgeAxis = ax;
            }
        }
    }
    auto toWorld = [&](const cyskalyr::Vec3& p) noexcept { return tfHull.translation + rot * p; };
    // The closest points of the two edges; false when they are farther apart than `reach`.
    auto edgeContact = [&](ContactManifold& m, float reach) noexcept {
        const ConvexHullShape::Edge& edge = sat.edges[edgeHull];
        cyskalyr::Vec3 onHull, onTri;
        closestPointsOnSegments(hull.vertices()[edge.v0], hull.vertices()[edge.v1], t[edgeTri], t[(edgeTri + 1) % 3], onHull, onTri);
        m.pointCount = 0;
        if (cyskalyr::lengthSquared(onTri - onHull) > reach * reach) return false;
        m.normal = fpm::normalizeOr(rot * edgeAxis, cyskalyr::Vec3::unitZ(), 1e-6f);
        pushPoint(m, toWorld(onHull), toWorld(onTri), cyskalyr::dot(onTri - onHull, edgeAxis), makeFeature(kFeatEdge, 0, edgeIdx));
        return true;
    };

    ContactManifold m{};
    ClipVert facePoly[kMaxFaceVerts];
    ClipVert bufA[kMaxClipVerts];
    ClipVert bufB[kMaxClipVerts];
    const ClipVert triPoly[3] = {{t[0], clipVertexId(0)}, {t[1], clipVertexId(1)}, {t[2], clipVertexId(2)}};
    // Reference = the triangle, seen from the side of the hull (`axis` is its normal turned from the hull toward
    // it); incident = the face of the hull most turned along `toward`.
    auto triangleReference = [&](const cyskalyr::Vec3& axis, const cyskalyr::Vec3& toward) noexcept {
        m.pointCount = 0;
        m.normal = fpm::normalizeOr(rot * axis, cyskalyr::Vec3::unitZ(), 1e-6f);
        const cyskalyr::Vec3 refN = -axis;
        uint32_t incFace = 0;
        float incDot = -std::numeric_limits<float>::max();
        for (uint32_t f = 0; f < fc; ++f) {
            const float d = (sat.planeX[f] * toward.x + sat.planeY[f] * toward.y) + sat.planeZ[f] * toward.z;
            if (d > incDot) {
                incDot = d;
                incFace = f;
            }
        }
        const ClipVert* res = nullptr;
        const int cnt = hullFacePolygon(hull, incFace, facePoly);
        const int resCnt = (cnt >= 3) ? clipAgainstReference(triPoly, 3, refN, facePoly, cnt, bufA, bufB, &res) : 0;
        const float refOff = cyskalyr::dot(refN, t[0]);
        const uint32_t triSide = (cyskalyr::dot(triN, axis) <= 0.0f) ? 0u : 1u;
        const uint32_t faces = (triSide << 6) | fold6(incFace);
        for (int r = 0; r < resCnt; ++r) {
            const float sep = cyskalyr::dot(refN, res[r].p) - refOff;
            if (sep > specDist) continue;
            pushPoint(m, toWorld(res[r].p), toWorld(res[r].p - refN * sep), sep, makeFeature(kFeatPolyRefB, faces, res[r].id));
        }
    };
    // Reference = a face of the hull (outward = its normal); incident = the triangle.
    auto hullFaceReference = [&](uint32_t face) noexcept {
        const cyskalyr::Vec3 faceN{sat.planeX[face], sat.planeY[face], sat.planeZ[face]};
        m.pointCount = 0;
        m.normal = fpm::normalizeOr(rot * faceN, cyskalyr::Vec3::unitZ(), 1e-6f);
        const float faceOff = sat.planeD[face];
        const ClipVert* res = nullptr;
        const int cnt = hullFacePolygon(hull, face, facePoly);
        const int resCnt = (cnt >= 3) ? clipAgainstReference(facePoly, cnt, faceN, triPoly, 3, bufA, bufB, &res) : 0;
        const uint32_t triSide = (cyskalyr::dot(triN, faceN) <= 0.0f) ? 0u : 1u;
        const uint32_t faces = (fold6(face) << 6) | triSide;
        for (int r = 0; r < resCnt; ++r) {
            const float sep = cyskalyr::dot(faceN, res[r].p) - faceOff;
            if (sep > specDist) continue;
            pushPoint(m, toWorld(res[r].p - faceN * sep), toWorld(res[r].p), sep, makeFeature(kFeatPolyRefA, faces, res[r].id));
        }
    };

    // A contact is returned only when two points of the shapes witness it, as for two hulls: a point of a face
    // manifold is at the distance of its separation from the other shape, the two points of an edge contact are
    // on the shapes. When none is within the reach the edges were looked at with, the general path decides.
    const float witnessReach = (cyskalyr::max)(specDist, -(cyskalyr::max)(bestFaceSep, edgeFound ? edgeSep : bestFaceSep)) + 1e-3f; // cm
    auto witnessed = [&]() noexcept {
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            if (cyskalyr::abs(m.points[i].separation) <= witnessReach) return true;
        }
        return false;
    };

    if (!(edgeFound && edgeSep > bestFaceSep)) {
        // A face is the best axis: the place of the contact, unless the faces do not overlap seen along the axis.
        // The plane of the triangle is preferred to a face of the hull that is hardly better (0.1 cm): that face
        // is tried next. Else the shapes face each other by a vertex or an edge, which the general path measures
        // exactly.
        if (hullFaceSep > planeSep + 1e-1f) { // cm
            hullFaceReference(hullFace);
        } else {
            triangleReference(planeAxis, planeAxis);
            if (!witnessed() && hullFaceSep > planeSep) hullFaceReference(hullFace);
        }
        if (!witnessed()) return -1;
        out = m;
        return 1;
    }
    // A cross product of edges is the best axis. As the general path does with the direction of a contact: the
    // triangle, or the face of the hull most turned along the axis, carries the manifold when it is within 45
    // degrees, which keeps the same face from one step to the next while the hull rocks between that face and
    // its edge. Else, or when the faces do not overlap, the single point of the two edges.
    {
        constexpr float kMinAlign = 0.7f;
        constexpr float kRefBias = 0.02f;
        uint32_t faceOfHull = 0;
        float alignHull = -std::numeric_limits<float>::max();
        for (uint32_t f = 0; f < fc; ++f) {
            const float along = (sat.planeX[f] * edgeAxis.x + sat.planeY[f] * edgeAxis.y) + sat.planeZ[f] * edgeAxis.z;
            if (along > alignHull) {
                alignHull = along;
                faceOfHull = f;
            }
        }
        const float alongTri = cyskalyr::dot(triN, edgeAxis);
        const float alignTri = cyskalyr::abs(alongTri);
        const bool refOnHull = alignHull > alignTri + kRefBias;
        if ((refOnHull ? alignHull : alignTri) >= kMinAlign) {
            if (refOnHull) {
                hullFaceReference(faceOfHull);
            } else {
                triangleReference(alongTri >= 0.0f ? triN : -triN, edgeAxis);
            }
        }
        if (!witnessed() && !edgeContact(m, witnessReach)) return -1;
    }
    out = m;
    return 1;
}

/// A point inside a convex shape, in the frame of the shape. The origin is one for the primitives, not for a hull,
/// whose pivot may be on its base or outside of it; nor is the centre of its bounds (the corner of a cube).
cyskalyr::Vec3 innerPoint(const Shape& convex) noexcept {
    if (convex.type() != ShapeType::ConvexHull) {
        return cyskalyr::Vec3::zero();
    }
    const auto& hull = static_cast<const ConvexHullShape&>(convex);
    const ConvexHullShape::SatData* const sat = hull.satData();
    return sat != nullptr ? sat->center : hull.centerOfMass();
}

// Internal edges. A convex shape meets a surface one triangle at a time, and a triangle alone cannot tell a wall from
// the side of its neighbour: a crate sliding on a flat floor bumps into the edges of the triangles ahead of it. The
// cooker marks the edges that nothing can bump into (flat or concave), the inactive edges, and a contact on one of
// them is turned to the normal of the face: the way out is up.
//
// Not always. A crate beside a platform, or a ball against a kerb higher than its centre, touches the border of the
// top face too, from the side, and that face would lift it, or hold it in the air. Yet a crate sunk deep in a fine grid
// looks the same to each triangle under it, and needs them all to come out. Only the rest of the surface tells the
// two apart: beside a platform, the shape touches a wall that pushes it the same way. So these contacts wait for the
// whole surface to be seen (SurfaceContacts).
struct TriangleContact {
    cyskalyr::Vec3 faceNormal{}; ///< the normal of the triangle
    bool fromTheSide = false;    ///< turned to the normal of the face although the shape is beside it, by the look of it
    cyskalyr::Vec3 sideNormal{}; ///< then, the normal before it was turned (from the convex shape to the triangle)
};

/// A shape is beside a face, not lying on it, when it goes this far below its plane...
constexpr float kBesideDepth = 4.0f; // cm
/// ...and the contact pushes it at more than 25 degrees from the normal of the face (cosine).
constexpr float kSquareContactCos = 0.9f;

/// The lowest point of the side of a lying capsule or cylinder toward -up, in the cross-section of a point of its
/// surface. The point itself for another shape, or when the shape stands on its end.
cyskalyr::Vec3 lowestOnSide(const Shape& convex, const cyskalyr::RigidTransform& tf, const cyskalyr::Vec3& up, const cyskalyr::Vec3& onSurface) noexcept {
    float radius = 0.0f;
    float halfHeight = 0.0f;
    if (convex.type() == ShapeType::Capsule) {
        radius = static_cast<const CapsuleShape&>(convex).radius();
        halfHeight = static_cast<const CapsuleShape&>(convex).halfHeight();
    } else if (convex.type() == ShapeType::Cylinder) {
        radius = static_cast<const CylinderShape&>(convex).radius();
        halfHeight = static_cast<const CylinderShape&>(convex).halfHeight();
    } else {
        return onSurface;
    }
    const cyskalyr::Vec3 axis = cyskalyr::rotate(tf.rotation, cyskalyr::Vec3::unitZ());
    const float along = cyskalyr::dot(axis, up);
    if (cyskalyr::abs(along) > 0.7f) {
        return onSurface;
    }
    const float t = cyskalyr::clamp(cyskalyr::dot(onSurface - tf.translation, axis), -halfHeight, halfHeight);
    const cyskalyr::Vec3 out = (convex.type() == ShapeType::Capsule) ? up : (up - axis * along) * (1.0f / cyskalyr::sqrt(1.0f - along * along));
    return tf.translation + axis * t - out * radius;
}

bool collideConvexTriangle(
    const Shape& convex,
    const cyskalyr::RigidTransform& tfC,
    const cyskalyr::Vec3 w[3],
    uint8_t activeEdges,
    float specDist,
    ContactManifold& out,
    TriangleContact& info) noexcept {
    const cyskalyr::Vec3& w0 = w[0];
    const cyskalyr::Vec3& w1 = w[1];
    const cyskalyr::Vec3& w2 = w[2];
    const cyskalyr::Vec3 triNormal = fpm::normalizeOr(cyskalyr::cross(w1 - w0, w2 - w0), cyskalyr::Vec3::zero(), 1e-6f);
    if (cyskalyr::lengthSquared(triNormal) <= 1e-12f) {
        return false;
    }
    info.faceNormal = triNormal;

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
            if (signedPlaneDist - sph.radius() < -kBesideDepth && cyskalyr::dot(pushNormalFromTri, triNormal) < kSquareContactCos) {
                if (sep > 0.0f) return false; // beside the triangle, and not touching it
                info.fromTheSide = true;
                info.sideNormal = -pushNormalFromTri;
            }
            pushNormalFromTri = triNormal;
            sep = signedPlaneDist - sph.radius();
            pointB = tfC.translation - triNormal * signedPlaneDist;
            if (sep > specDist) return false;
        } else if (featureMask == 0 && cyskalyr::dot(pushNormalFromTri, triNormal) < 0.0f && signedPlaneDist > -5.0f) { // cm
            // The centre went through the face. Below the plane but off the triangle, it is beside it (a kerb).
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
        } else if (convex.type() == ShapeType::ConvexHull) {
            const auto& hull = static_cast<const ConvexHullShape&>(convex);
            if (const ConvexHullShape::SatData* sat = hull.satData()) {
                res = collideHullTriangle(hull, *sat, tfC, w, specDist, m);
            }
        }
        if (res < 0) {
            if (orientedBoundsApartFromTriangle(convex, tfC, w, specDist)) {
                return false;
            }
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
    const float centerPlaneDist = cyskalyr::dot(cyskalyr::transformPoint(tfC, innerPoint(convex)) - w0, triNormal);
    if (centerPlaneDist > 0.0f && activeEdges != 0x7u) {
        const float align = cyskalyr::dot(-m.normal, triNormal);
        if (align < 1.0f - 1e-6f) {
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
                if (planeSep < -kBesideDepth && align < kSquareContactCos) {
                    const auto touches = [](const ContactPoint& p) noexcept { return p.separation <= 0.0f; };
                    if (std::none_of(m.points.begin(), m.points.begin() + m.pointCount, touches)) {
                        return false;
                    }
                    info.fromTheSide = true;
                    info.sideNormal = m.normal;
                }
                m.normal = -triNormal;
                for (uint8_t i = 0; i < m.pointCount; ++i) {
                    // What touches a plane is the bottom of a round side. A point left higher on it comes down as the
                    // shape rolls, and the solver would take that for an impact.
                    m.points[i].worldPointA = lowestOnSide(convex, tfC, triNormal, m.points[i].worldPointA);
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

/// The contacts of a convex shape with the triangles of one surface, as they come. Those that lift it out of a face it
/// may only be beside wait for the end, and are dropped when the shape touches a wall that pushes it the same way.
class SurfaceContacts {
public:
    explicit SurfaceContacts(std::vector<ContactManifold>& out) noexcept : out_(out), start_(out.size()) {}

    void add(const ContactManifold& m, const TriangleContact& info) {
        if (!info.fromTheSide) {
            if (cyskalyr::dot(m.normal, info.faceNormal) < -kSquareContactCos && !touchesWall(m.normal, kSameWallCos)
                && wallCount_ < kMaxWalls) {
                walls_[wallCount_++] = m.normal;
            }
            mergeOrAppend(out_, start_, m);
            return;
        }
        // The triangles of one face that push the same way are one contact: a crate sunk in a fine grid has a hundred
        // of them, and each says something of where the floor carries it.
        for (uint32_t i = 0; i < waitingCount_; ++i) {
            Waiting& w = waiting(i);
            if (cyskalyr::dot(w.sideNormal, info.sideNormal) > kSquareContactCos && cyskalyr::dot(w.contacts.normal, m.normal) > 0.999f) {
                for (uint8_t p = 0; p < m.pointCount; ++p) {
                    w.contacts.addPoint(m.points[p]);
                }
                return;
            }
        }
        if (waitingCount_ < kMaxWaiting) {
            ::new (static_cast<void*>(waiting_ + waitingCount_ * sizeof(Waiting))) Waiting{info.sideNormal, m};
            ++waitingCount_;
        } else {
            mergeOrAppend(out_, start_, m); // no room to wait: better held than let through
        }
    }

    void finish() {
        for (uint32_t i = 0; i < waitingCount_; ++i) {
            const Waiting& w = waiting(i);
            if (!touchesWall(w.sideNormal, kSquareContactCos)) {
                mergeOrAppend(out_, start_, w.contacts);
            }
        }
    }

private:
    struct Waiting {
        cyskalyr::Vec3 sideNormal;
        ContactManifold contacts;
    };
    static_assert(std::is_trivially_destructible_v<Waiting>);
    static constexpr uint32_t kMaxWaiting = 32; ///< faces times ways to push: a few, but on a rough and fine surface
    static constexpr uint32_t kMaxWalls = 16;
    static constexpr float kSameWallCos = 0.995f;

    [[nodiscard]] Waiting& waiting(uint32_t i) noexcept {
        return *std::launder(reinterpret_cast<Waiting*>(waiting_ + i * sizeof(Waiting)));
    }

    /// Whether a face of the surface, touched squarely, pushes the shape along this normal.
    [[nodiscard]] bool touchesWall(const cyskalyr::Vec3& normal, float cosine) const noexcept {
        for (uint32_t i = 0; i < wallCount_; ++i) {
            if (cyskalyr::dot(walls_[i], normal) > cosine) {
                return true;
            }
        }
        return false;
    }

    std::vector<ContactManifold>& out_;
    size_t start_;
    uint32_t waitingCount_ = 0;
    uint32_t wallCount_ = 0;
    cyskalyr::Vec3 walls_[kMaxWalls];
    alignas(Waiting) std::byte waiting_[kMaxWaiting * sizeof(Waiting)]; // built one by one: not cleared for each pair
};

void collideRecursive(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float specDist,
    uint32_t ctx,
    std::vector<ContactManifold>& outManifolds,
    uint32_t* pairCache = nullptr) {
    // 1. Compound decomposition. Children are culled by AABB first; contact local points are converted back
    //    to the BODY frame after the recursion (the solver rotates them with the body rotation), and the child
    //    index is mixed into the feature ids so sibling children never share a warm-start slot.
    if (shapeA.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(shapeA);
        const cyskalyr::Aabb otherInA = cyskalyr::inflated(cyskalyr::transformed(cyskalyr::relativeTo(tfB, tfA), shapeB.localBounds()), specDist);
        comp.queryChildren(otherInA, [&](uint32_t i) {
            const auto& sub = comp.children()[i];
            const size_t start = outManifolds.size();
            collideRecursive(*sub.shape, childPose(tfA, sub.localTransform), shapeB, tfB, specDist,
                             mixContext(ctx, i + 1u), outManifolds);
            for (size_t m = start; m < outManifolds.size(); ++m) {
                auto& man = outManifolds[m];
                for (uint8_t p = 0; p < man.pointCount; ++p) {
                    man.points[p].localPointA = cyskalyr::inverseTransformPoint(tfA, man.points[p].worldPointA);
                }
            }
        });
        return;
    }
    if (shapeB.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(shapeB);
        const cyskalyr::Aabb otherInB = cyskalyr::inflated(cyskalyr::transformed(cyskalyr::relativeTo(tfA, tfB), shapeA.localBounds()), specDist);
        comp.queryChildren(otherInB, [&](uint32_t i) {
            const auto& sub = comp.children()[i];
            const size_t start = outManifolds.size();
            collideRecursive(shapeA, tfA, *sub.shape, childPose(tfB, sub.localTransform), specDist,
                             mixContext(ctx, (i + 1u) | 0x80000000u), outManifolds);
            for (size_t m = start; m < outManifolds.size(); ++m) {
                auto& man = outManifolds[m];
                for (uint8_t p = 0; p < man.pointCount; ++p) {
                    man.points[p].localPointB = cyskalyr::inverseTransformPoint(tfB, man.points[p].worldPointB);
                }
            }
        });
        return;
    }

    // 2. Convex vs Convex
    if (shapeA.isConvex() && shapeB.isConvex()) {
        ContactManifold m{};
        bool localPointsSet = false;
        if (collideConvexPair(shapeA, tfA, shapeB, tfB, specDist, m, pairCache, &localPointsSet)) {
            if (!localPointsSet) {
                finalizeLocalPoints(m, tfA, tfB);
            }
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
        SurfaceContacts contacts(outManifolds);
        mesh.queryAabbLocal(qBox, [&](uint32_t ti) {
            const MeshTriangle& tri = tris[ti];
            const cyskalyr::Vec3 w[3] = {
                cyskalyr::transformPoint(tfB, verts[tri.i0]),
                cyskalyr::transformPoint(tfB, verts[tri.i1]),
                cyskalyr::transformPoint(tfB, verts[tri.i2]),
            };
            ContactManifold m{};
            TriangleContact info{};
            if (collideConvexTriangle(shapeA, tfA, w, tri.activeEdges, specDist, m, info)) {
                finalizeLocalPoints(m, tfA, tfB);
                applyContext(m, mixContext(ctx, ti ^ 0x5BD1E995u));
                contacts.add(m, info);
            }
        });
        contacts.finish();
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
        SurfaceContacts contacts(outManifolds);
        hf.queryTrianglesLocal(qBox, [&](const HeightFieldTriangle& ht) {
            const cyskalyr::Vec3 w[3] = {
                cyskalyr::transformPoint(tfB, ht.v[0]),
                cyskalyr::transformPoint(tfB, ht.v[1]),
                cyskalyr::transformPoint(tfB, ht.v[2]),
            };
            ContactManifold m{};
            TriangleContact info{};
            if (collideConvexTriangle(shapeA, tfA, w, ht.activeEdges, specDist, m, info)) {
                finalizeLocalPoints(m, tfA, tfB);
                applyContext(m, mixContext(ctx, ht.triId ^ 0x5BD1E995u));
                contacts.add(m, info);
            }
        });
        contacts.finish();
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
    uint32_t& separatingAxisCache) {
    // Two convex shapes give one manifold at most: no feature id to make unique, and the cache is theirs (two
    // boxes keep the axis that separated them, other shapes the direction).
    if (shapeA.isConvex() && shapeB.isConvex()) {
        collideRecursive(shapeA, tfA, shapeB, tfB, specDist, 0u, outManifolds, &separatingAxisCache);
    } else {
        collideShapes(shapeA, tfA, shapeB, tfB, specDist, outManifolds);
    }
}

} // namespace cyphys
