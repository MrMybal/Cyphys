#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/ConvexHullShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/TriangleMeshShape.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace cyphys {

void ContactManifold::addPoint(const ContactPoint& pt) noexcept {
    // Check if very close to an existing contact point; if so keep deeper one.
    for (uint8_t i = 0; i < pointCount; ++i) {
        if ((points[i].worldPointA - pt.worldPointA).lengthSq() < 1e-5f) {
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
        const Vec3 ab = cand[b].worldPointA - cand[a].worldPointA;
        const Vec3 ac = cand[c].worldPointA - cand[a].worldPointA;
        const Vec3 ad = cand[d].worldPointA - cand[a].worldPointA;
        return ab.cross(ac).lengthSq() + ac.cross(ad).lengthSq();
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

namespace {

inline void flipManifold(ContactManifold& m) noexcept {
    m.normal = -m.normal;
    for (uint8_t i = 0; i < m.pointCount; ++i) {
        std::swap(m.points[i].localPointA, m.points[i].localPointB);
        std::swap(m.points[i].worldPointA, m.points[i].worldPointB);
    }
}

void closestPointsOnSegments(
    const Vec3& p1,
    const Vec3& q1,
    const Vec3& p2,
    const Vec3& q2,
    Vec3& outC1,
    Vec3& outC2) noexcept {
    const Vec3 d1 = q1 - p1;
    const Vec3 d2 = q2 - p2;
    const Vec3 r = p1 - p2;
    const float a = d1.dot(d1);
    const float e = d2.dot(d2);
    const float f = d2.dot(r);

    float s = 0.0f;
    float t = 0.0f;
    if (a <= math::kSmallEpsilon && e <= math::kSmallEpsilon) {
        outC1 = p1;
        outC2 = p2;
        return;
    }
    if (a <= math::kSmallEpsilon) {
        t = math::clamp(f / e, 0.0f, 1.0f);
    } else {
        const float c = d1.dot(r);
        if (e <= math::kSmallEpsilon) {
            s = math::clamp(-c / a, 0.0f, 1.0f);
        } else {
            const float b = d1.dot(d2);
            const float denom = a * e - b * b;
            if (denom > math::kSmallEpsilon) {
                s = math::clamp((b * f - c * e) / denom, 0.0f, 1.0f);
            } else {
                s = 0.0f;
            }
            t = (b * s + f) / e;
            if (t < 0.0f) {
                t = 0.0f;
                s = math::clamp(-c / a, 0.0f, 1.0f);
            } else if (t > 1.0f) {
                t = 1.0f;
                s = math::clamp((b - c) / a, 0.0f, 1.0f);
            }
        }
    }
    outC1 = p1 + d1 * s;
    outC2 = p2 + d2 * t;
}

bool collideSphereSphere(
    const SphereShape& a,
    const Transform& tfA,
    const SphereShape& b,
    const Transform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const Vec3 d = tfB.position - tfA.position;
    const float distSq = d.lengthSq();
    const float rSum = a.radius() + b.radius();
    const float maxD = rSum + specDist;
    if (distSq > maxD * maxD) {
        return false;
    }
    const float dist = std::sqrt(distSq);
    const Vec3 n = (dist > math::kEpsilon) ? (d * (1.0f / dist)) : Vec3::unitY();
    out.normal = n;
    ContactPoint cp{};
    cp.worldPointA = tfA.position + n * a.radius();
    cp.worldPointB = tfB.position - n * b.radius();
    cp.localPointA = tfA.inverseTransformPoint(cp.worldPointA);
    cp.localPointB = tfB.inverseTransformPoint(cp.worldPointB);
    cp.separation = dist - rSum;
    cp.featureId = 1u;
    out.addPoint(cp);
    return true;
}

bool collideSphereBox(
    const SphereShape& sphere,
    const Transform& tfS,
    const BoxShape& box,
    const Transform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const Vec3 sLocal = tfB.inverseTransformPoint(tfS.position);
    const Vec3 he = box.halfExtents();
    const Vec3 clamped = clampVec(sLocal, -he, he);
    const Vec3 diff = sLocal - clamped;
    const float distSq = diff.lengthSq();
    const float maxD = sphere.radius() + specDist;
    if (distSq > maxD * maxD) {
        return false;
    }

    Vec3 localNormal;
    float separation;
    Vec3 localBoxPt = clamped;

    if (distSq > math::kSmallEpsilon) {
        // Sphere center outside box: normal points from Sphere (A) toward Box (B) = -diff
        const float dist = std::sqrt(distSq);
        localNormal = -(diff * (1.0f / dist));
        separation = dist - sphere.radius();
    } else {
        // Sphere center inside box: push out along shallowest face
        float minPen = he.x - math::abs(sLocal.x);
        int axis = 0;
        const float penY = he.y - math::abs(sLocal.y);
        if (penY < minPen) { minPen = penY; axis = 1; }
        const float penZ = he.z - math::abs(sLocal.z);
        if (penZ < minPen) { minPen = penZ; axis = 2; }

        localNormal = Vec3::zero();
        const float sign = (sLocal[axis] >= 0.0f) ? 1.0f : -1.0f;
        // Outward face normal from box is +sign; normal from A(sphere) to B(box) is -outward!
        localNormal[axis] = -sign;
        localBoxPt[axis] = sign * he[axis];
        separation = -(minPen + sphere.radius());
    }

    const Vec3 worldNormal = tfB.transformDir(localNormal).normalized(Vec3::unitY());
    out.normal = worldNormal;
    ContactPoint cp{};
    cp.worldPointA = tfS.position + worldNormal * sphere.radius();
    cp.worldPointB = tfB.transformPoint(localBoxPt);
    cp.localPointA = tfS.inverseTransformPoint(cp.worldPointA);
    cp.localPointB = localBoxPt;
    cp.separation = separation;
    cp.featureId = 2u;
    out.addPoint(cp);
    return true;
}

bool collideSphereCapsule(
    const SphereShape& sphere,
    const Transform& tfS,
    const CapsuleShape& cap,
    const Transform& tfC,
    float specDist,
    ContactManifold& out) noexcept {
    const Vec3 sLocal = tfC.inverseTransformPoint(tfS.position);
    const float clampedY = math::clamp(sLocal.y, -cap.halfHeight(), cap.halfHeight());
    const Vec3 capPtWorld = tfC.transformPoint({0.0f, clampedY, 0.0f});
    const Vec3 d = capPtWorld - tfS.position;
    const float distSq = d.lengthSq();
    const float rSum = sphere.radius() + cap.radius();
    const float maxD = rSum + specDist;
    if (distSq > maxD * maxD) {
        return false;
    }
    const float dist = std::sqrt(distSq);
    const Vec3 n = (dist > math::kEpsilon) ? (d * (1.0f / dist)) : Vec3::unitY();
    out.normal = n;
    ContactPoint cp{};
    cp.worldPointA = tfS.position + n * sphere.radius();
    cp.worldPointB = capPtWorld - n * cap.radius();
    cp.localPointA = tfS.inverseTransformPoint(cp.worldPointA);
    cp.localPointB = tfC.inverseTransformPoint(cp.worldPointB);
    cp.separation = dist - rSum;
    cp.featureId = 3u;
    out.addPoint(cp);
    return true;
}

bool collideCapsuleCapsule(
    const CapsuleShape& a,
    const Transform& tfA,
    const CapsuleShape& b,
    const Transform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const Vec3 a0 = tfA.transformPoint({0.0f, -a.halfHeight(), 0.0f});
    const Vec3 a1 = tfA.transformPoint({0.0f, a.halfHeight(), 0.0f});
    const Vec3 b0 = tfB.transformPoint({0.0f, -b.halfHeight(), 0.0f});
    const Vec3 b1 = tfB.transformPoint({0.0f, b.halfHeight(), 0.0f});

    Vec3 cA, cB;
    closestPointsOnSegments(a0, a1, b0, b1, cA, cB);
    const Vec3 d = cB - cA;
    const float distSq = d.lengthSq();
    const float rSum = a.radius() + b.radius();
    const float maxD = rSum + specDist;
    if (distSq > maxD * maxD) {
        return false;
    }
    const float dist = std::sqrt(distSq);
    const Vec3 n = (dist > math::kEpsilon) ? (d * (1.0f / dist)) : Vec3::unitY();
    out.normal = n;
    ContactPoint cp{};
    cp.worldPointA = cA + n * a.radius();
    cp.worldPointB = cB - n * b.radius();
    cp.localPointA = tfA.inverseTransformPoint(cp.worldPointA);
    cp.localPointB = tfB.inverseTransformPoint(cp.worldPointB);
    cp.separation = dist - rSum;
    cp.featureId = 4u;
    out.addPoint(cp);
    return true;
}

// Sutherland-Hodgman polygon clipping against plane dot(planeNormal, p) <= planeOffset
struct ClipVert {
    Vec3 p;
    uint32_t id;
};

int clipPolygonAgainstPlane(
    const ClipVert* inVerts,
    int inCount,
    const Vec3& planeNormal,
    float planeOffset,
    ClipVert* outVerts) noexcept {
    int outCount = 0;
    if (inCount <= 0) return 0;

    ClipVert prev = inVerts[inCount - 1];
    float prevDist = planeNormal.dot(prev.p) - planeOffset;

    for (int i = 0; i < inCount; ++i) {
        const ClipVert cur = inVerts[i];
        const float curDist = planeNormal.dot(cur.p) - planeOffset;
        const bool prevIn = prevDist <= 0.0f;
        const bool curIn = curDist <= 0.0f;

        if (prevIn && curIn) {
            if (outCount < 16) outVerts[outCount++] = cur;
        } else if (prevIn && !curIn) {
            const float denom = prevDist - curDist;
            const float alpha = (math::abs(denom) > math::kSmallEpsilon) ? (prevDist / denom) : 0.0f;
            if (outCount < 16) {
                outVerts[outCount++] = ClipVert{prev.p + (cur.p - prev.p) * alpha, cur.id ^ 0x100u};
            }
        } else if (!prevIn && curIn) {
            const float denom = prevDist - curDist;
            const float alpha = (math::abs(denom) > math::kSmallEpsilon) ? (prevDist / denom) : 0.0f;
            if (outCount < 16) {
                outVerts[outCount++] = ClipVert{prev.p + (cur.p - prev.p) * alpha, prev.id ^ 0x200u};
            }
            if (outCount < 16) outVerts[outCount++] = cur;
        }

        prev = cur;
        prevDist = curDist;
    }
    return outCount;
}

// Exact Box-Box SAT + Sutherland-Hodgman 4-point face clipping.
bool collideBoxBox(
    const BoxShape& boxA,
    const Transform& tfA,
    const BoxShape& boxB,
    const Transform& tfB,
    float specDist,
    ContactManifold& out) noexcept {
    const Mat3 rotA = tfA.rotation.toMat3();
    const Mat3 rotB = tfB.rotation.toMat3();
    const Vec3 extA = boxA.halfExtents();
    const Vec3 extB = boxB.halfExtents();
    const Vec3 d = tfB.position - tfA.position;

    auto projectExtent = [](const Mat3& rot, const Vec3& ext, const Vec3& axis) noexcept -> float {
        return math::abs(rot.c0.dot(axis)) * ext.x
             + math::abs(rot.c1.dot(axis)) * ext.y
             + math::abs(rot.c2.dot(axis)) * ext.z;
    };

    float maxSep = -std::numeric_limits<float>::max();
    int bestAxis = -1; // 0..2: face A, 3..5: face B, 6..14: edge-edge
    Vec3 bestNormal = Vec3::unitY();

    // 1. Face axes of A (0..2)
    for (int i = 0; i < 3; ++i) {
        Vec3 axis = rotA.column(i);
        const float centerDist = d.dot(axis);
        if (centerDist < 0.0f) axis = -axis;
        const float sep = math::abs(centerDist) - (extA[i] + projectExtent(rotB, extB, axis));
        if (sep > specDist) return false;
        if (sep > maxSep) {
            maxSep = sep;
            bestAxis = i;
            bestNormal = axis;
        }
    }

    // 2. Face axes of B (3..5)
    for (int i = 0; i < 3; ++i) {
        Vec3 axis = rotB.column(i);
        const float centerDist = d.dot(axis);
        if (centerDist < 0.0f) axis = -axis;
        const float sep = math::abs(centerDist) - (projectExtent(rotA, extA, axis) + extB[i]);
        if (sep > specDist) return false;
        if (sep > maxSep + 1e-5f) { // slight preference for A's face on ties for determinism
            maxSep = sep;
            bestAxis = 3 + i;
            bestNormal = axis;
        }
    }

    // 3. Edge-edge cross products (6..14) with small face-bias to prefer stable face manifolds
    const float bestFaceSep = maxSep;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Vec3 axis = rotA.column(i).cross(rotB.column(j));
            const float lenSq = axis.lengthSq();
            if (lenSq <= 1e-6f) continue;
            axis = axis * (1.0f / std::sqrt(lenSq));
            if (d.dot(axis) < 0.0f) axis = -axis;
            const float sep = math::abs(d.dot(axis))
                - (projectExtent(rotA, extA, axis) + projectExtent(rotB, extB, axis));
            if (sep > specDist) return false;
            if (sep > maxSep && sep > bestFaceSep + 0.005f) {
                maxSep = sep;
                bestAxis = 6 + i * 3 + j;
                bestNormal = axis;
            }
        }
    }

    out.normal = bestNormal; // points from A toward B

    // Edge-edge contact
    if (bestAxis >= 6) {
        const int edgeA = (bestAxis - 6) / 3;
        const int edgeB = (bestAxis - 6) % 3;

        Vec3 ptA = tfA.position;
        for (int k = 0; k < 3; ++k) {
            if (k == edgeA) continue;
            const Vec3 ax = rotA.column(k);
            ptA += ax * ((ax.dot(bestNormal) >= 0.0f) ? extA[k] : -extA[k]);
        }
        Vec3 ptB = tfB.position;
        for (int k = 0; k < 3; ++k) {
            if (k == edgeB) continue;
            const Vec3 ax = rotB.column(k);
            ptB += ax * ((ax.dot(bestNormal) <= 0.0f) ? extB[k] : -extB[k]);
        }

        const Vec3 dirA = rotA.column(edgeA) * extA[edgeA];
        const Vec3 dirB = rotB.column(edgeB) * extB[edgeB];
        Vec3 cA, cB;
        closestPointsOnSegments(ptA - dirA, ptA + dirA, ptB - dirB, ptB + dirB, cA, cB);

        ContactPoint cp{};
        cp.worldPointA = cA;
        cp.worldPointB = cB;
        cp.localPointA = tfA.inverseTransformPoint(cA);
        cp.localPointB = tfB.inverseTransformPoint(cB);
        cp.separation = maxSep;
        cp.featureId = static_cast<uint32_t>(bestAxis);
        out.addPoint(cp);
        return true;
    }

    // Face-face / Face-edge / Face-vertex clipping via Sutherland-Hodgman!
    const bool refIsA = (bestAxis < 3);
    const Transform& tfRef = refIsA ? tfA : tfB;
    const Transform& tfInc = refIsA ? tfB : tfA;
    const Mat3& rotRef = refIsA ? rotA : rotB;
    const Mat3& rotInc = refIsA ? rotB : rotA;
    const Vec3& extRef = refIsA ? extA : extB;
    const Vec3& extInc = refIsA ? extB : extA;
    const int refAxisIdx = refIsA ? bestAxis : (bestAxis - 3);
    // Outward normal of reference face
    const Vec3 refNormal = refIsA ? bestNormal : -bestNormal;

    // Find incident face on inc box (most anti-parallel to refNormal)
    int incAxis = 0;
    float minDot = std::numeric_limits<float>::max();
    float incSign = 1.0f;
    for (int i = 0; i < 3; ++i) {
        const float dPos = rotInc.column(i).dot(refNormal);
        if (dPos < minDot) { minDot = dPos; incAxis = i; incSign = 1.0f; }
        if (-dPos < minDot) { minDot = -dPos; incAxis = i; incSign = -1.0f; }
    }

    const int incU = (incAxis + 1) % 3;
    const int incV = (incAxis + 2) % 3;
    const Vec3 incCenter = tfInc.position + rotInc.column(incAxis) * (incSign * extInc[incAxis]);
    const Vec3 uVec = rotInc.column(incU) * extInc[incU];
    const Vec3 vVec = rotInc.column(incV) * extInc[incV];

    ClipVert polyA[16];
    ClipVert polyB[16];
    const uint32_t baseFeat = static_cast<uint32_t>(bestAxis * 64 + incAxis * 8);
    polyA[0] = {incCenter - uVec - vVec, baseFeat + 0};
    polyA[1] = {incCenter + uVec - vVec, baseFeat + 1};
    polyA[2] = {incCenter + uVec + vVec, baseFeat + 2};
    polyA[3] = {incCenter - uVec + vVec, baseFeat + 3};
    int count = 4;

    const int refU = (refAxisIdx + 1) % 3;
    const int refV = (refAxisIdx + 2) % 3;
    const Vec3 refUAxis = rotRef.column(refU);
    const Vec3 refVAxis = rotRef.column(refV);
    const float refCenterU = tfRef.position.dot(refUAxis);
    const float refCenterV = tfRef.position.dot(refVAxis);

    count = clipPolygonAgainstPlane(polyA, count, refUAxis, refCenterU + extRef[refU], polyB);
    count = clipPolygonAgainstPlane(polyB, count, -refUAxis, -refCenterU + extRef[refU], polyA);
    count = clipPolygonAgainstPlane(polyA, count, refVAxis, refCenterV + extRef[refV], polyB);
    count = clipPolygonAgainstPlane(polyB, count, -refVAxis, -refCenterV + extRef[refV], polyA);

    const float refPlaneOffset = tfRef.position.dot(refNormal) + extRef[refAxisIdx];
    for (int i = 0; i < count; ++i) {
        const float sep = refNormal.dot(polyA[i].p) - refPlaneOffset;
        if (sep <= specDist) {
            ContactPoint cp{};
            const Vec3 projOnRef = polyA[i].p - refNormal * sep;
            if (refIsA) {
                cp.worldPointA = projOnRef;
                cp.worldPointB = polyA[i].p;
            } else {
                cp.worldPointA = polyA[i].p;
                cp.worldPointB = projOnRef;
            }
            cp.localPointA = tfA.inverseTransformPoint(cp.worldPointA);
            cp.localPointB = tfB.inverseTransformPoint(cp.worldPointB);
            cp.separation = sep;
            cp.featureId = polyA[i].id;
            out.addPoint(cp);
        }
    }
    return out.pointCount > 0;
}

// ============================================================================
// General Convex-Convex: GJK + EPA + Support Manifold
// ============================================================================
struct SupportVert {
    Vec3 p;  // pA - pB
    Vec3 pA;
    Vec3 pB;
};

SupportVert minkowskiSupport(
    const Shape& shapeA,
    const Transform& tfA,
    const Shape& shapeB,
    const Transform& tfB,
    const Vec3& dir) noexcept {
    const Vec3 dA = tfA.inverseTransformDir(dir);
    const Vec3 dB = tfB.inverseTransformDir(-dir);
    const Vec3 pA = tfA.transformPoint(shapeA.support(dA));
    const Vec3 pB = tfB.transformPoint(shapeB.support(dB));
    return SupportVert{pA - pB, pA, pB};
}

struct EpaFace {
    uint32_t a, b, c;
    Vec3 normal;
    float dist;
    bool alive;
};

bool buildEpaFace(
    const std::vector<SupportVert>& verts,
    uint32_t a,
    uint32_t b,
    uint32_t c,
    EpaFace& out) noexcept {
    const Vec3 ab = verts[b].p - verts[a].p;
    const Vec3 ac = verts[c].p - verts[a].p;
    Vec3 n = ab.cross(ac);
    const float lenSq = n.lengthSq();
    if (lenSq <= 1e-12f) {
        return false;
    }
    n = n * (1.0f / std::sqrt(lenSq));
    float d = n.dot(verts[a].p);
    if (d < 0.0f) {
        std::swap(b, c);
        n = -n;
        d = -d;
    }
    out = EpaFace{a, b, c, n, d, true};
    return true;
}

bool collideConvexGjkEpa(
    const Shape& shapeA,
    const Transform& tfA,
    const Shape& shapeB,
    const Transform& tfB,
    float specDist,
    ContactManifold& out) {
    Vec3 dir = tfB.position - tfA.position;
    if (dir.lengthSq() <= math::kSmallEpsilon) {
        dir = Vec3::unitY();
    }

    SupportVert simplex[4];
    int count = 0;
    simplex[count++] = minkowskiSupport(shapeA, tfA, shapeB, tfB, dir);
    dir = -simplex[0].p;

    bool intersected = false;
    for (int iter = 0; iter < 48; ++iter) {
        if (dir.lengthSq() <= math::kSmallEpsilon) {
            intersected = true;
            break;
        }
        const SupportVert a = minkowskiSupport(shapeA, tfA, shapeB, tfB, dir);
        const float dotAD = a.p.dot(dir);
        if (dotAD < 0.0f) {
            // Separated — check speculative contact distance
            if (specDist > 0.0f) {
                const Vec3 unitD = dir.normalized();
                const float gap = -a.p.dot(unitD);
                if (gap <= specDist) {
                    out.normal = unitD;
                    ContactPoint cp{};
                    cp.worldPointA = a.pA;
                    cp.worldPointB = a.pB;
                    cp.localPointA = tfA.inverseTransformPoint(cp.worldPointA);
                    cp.localPointB = tfB.inverseTransformPoint(cp.worldPointB);
                    cp.separation = gap;
                    cp.featureId = 0x5000u;
                    out.addPoint(cp);
                    return true;
                }
            }
            return false;
        }
        simplex[count++] = a;

        if (count == 2) {
            const Vec3 b = simplex[0].p;
            const Vec3 ab = b - a.p;
            const Vec3 ao = -a.p;
            if (ab.dot(ao) > 0.0f) {
                dir = ab.cross(ao).cross(ab);
                if (dir.lengthSq() <= math::kSmallEpsilon) {
                    intersected = true;
                    break;
                }
            } else {
                simplex[0] = a;
                count = 1;
                dir = ao;
            }
        } else if (count == 3) {
            const Vec3 b = simplex[1].p;
            const Vec3 c = simplex[0].p;
            const Vec3 ab = b - a.p;
            const Vec3 ac = c - a.p;
            const Vec3 ao = -a.p;
            const Vec3 abc = ab.cross(ac);

            if (abc.cross(ac).dot(ao) > 0.0f) {
                if (ac.dot(ao) > 0.0f) {
                    simplex[1] = a;
                    count = 2;
                    dir = ac.cross(ao).cross(ac);
                } else {
                    simplex[0] = simplex[1];
                    simplex[1] = a;
                    count = 2;
                    dir = ab.cross(ao).cross(ab);
                }
            } else if (ab.cross(abc).dot(ao) > 0.0f) {
                simplex[0] = simplex[1];
                simplex[1] = a;
                count = 2;
                dir = ab.cross(ao).cross(ab);
            } else {
                if (abc.dot(ao) > 0.0f) {
                    dir = abc;
                } else {
                    std::swap(simplex[0], simplex[1]);
                    dir = -abc;
                }
            }
        } else if (count == 4) {
            const Vec3 b = simplex[2].p;
            const Vec3 c = simplex[1].p;
            const Vec3 d = simplex[0].p;
            const Vec3 ab = b - a.p;
            const Vec3 ac = c - a.p;
            const Vec3 ad = d - a.p;
            const Vec3 ao = -a.p;

            const Vec3 abc = ab.cross(ac);
            const Vec3 acd = ac.cross(ad);
            const Vec3 adb = ad.cross(ab);

            if (abc.dot(ao) > 0.0f) {
                simplex[0] = simplex[1];
                simplex[1] = simplex[2];
                simplex[2] = a;
                count = 3;
                dir = abc;
            } else if (acd.dot(ao) > 0.0f) {
                simplex[2] = a;
                count = 3;
                dir = acd;
            } else if (adb.dot(ao) > 0.0f) {
                simplex[1] = simplex[0];
                simplex[0] = simplex[2];
                simplex[2] = a;
                count = 3;
                dir = adb;
            } else {
                intersected = true;
                break;
            }
        }
    }

    if (!intersected) {
        return false;
    }

    // Blow up degenerate simplex (< 4 verts) into a 4-vertex tetrahedron for EPA
    const Vec3 searchAxes[6] = {
        {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1},
    };
    while (count < 4) {
        bool added = false;
        for (const Vec3& ax : searchAxes) {
            const SupportVert sv = minkowskiSupport(shapeA, tfA, shapeB, tfB, ax);
            bool dup = false;
            for (int i = 0; i < count; ++i) {
                if ((simplex[i].p - sv.p).lengthSq() <= 1e-6f) {
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                simplex[count++] = sv;
                added = true;
                break;
            }
        }
        if (!added) break;
    }
    if (count < 4) {
        return false;
    }

    std::vector<SupportVert> verts(simplex, simplex + 4);
    std::vector<EpaFace> faces;
    faces.reserve(64);
    const uint32_t initIdx[4][3] = {{0, 1, 2}, {0, 2, 3}, {0, 3, 1}, {1, 3, 2}};
    for (int i = 0; i < 4; ++i) {
        EpaFace f{};
        if (buildEpaFace(verts, initIdx[i][0], initIdx[i][1], initIdx[i][2], f)) {
            faces.push_back(f);
        }
    }
    if (faces.empty()) {
        return false;
    }

    size_t bestFace = 0;
    for (int iter = 0; iter < 40; ++iter) {
        float minDist = std::numeric_limits<float>::max();
        bestFace = faces.size();
        for (size_t i = 0; i < faces.size(); ++i) {
            if (faces[i].alive && faces[i].dist < minDist) {
                minDist = faces[i].dist;
                bestFace = i;
            }
        }
        if (bestFace == faces.size()) break;

        const Vec3 normal = faces[bestFace].normal;
        const SupportVert sv = minkowskiSupport(shapeA, tfA, shapeB, tfB, normal);
        const float sDist = sv.p.dot(normal);
        if (sDist - minDist <= 1e-4f) {
            break; // Converged!
        }

        const uint32_t newIdx = static_cast<uint32_t>(verts.size());
        verts.push_back(sv);

        std::vector<std::pair<uint32_t, uint32_t>> uniqueEdges;
        for (auto& f : faces) {
            if (!f.alive) continue;
            if (f.normal.dot(sv.p - verts[f.a].p) > 0.0f) {
                f.alive = false;
                const std::pair<uint32_t, uint32_t> eList[3] = {{f.a, f.b}, {f.b, f.c}, {f.c, f.a}};
                for (const auto& e : eList) {
                    auto rev = std::find(uniqueEdges.begin(), uniqueEdges.end(), std::make_pair(e.second, e.first));
                    if (rev != uniqueEdges.end()) {
                        uniqueEdges.erase(rev);
                    } else {
                        uniqueEdges.push_back(e);
                    }
                }
            }
        }

        for (const auto& e : uniqueEdges) {
            EpaFace nf{};
            if (buildEpaFace(verts, e.first, e.second, newIdx, nf)) {
                faces.push_back(nf);
            }
        }
    }

    if (bestFace >= faces.size()) {
        return false;
    }

    const EpaFace& bf = faces[bestFace];
    // In Minkowski difference A - B, moving B along +bf.normal moves (A - B) along -bf.normal,
    // separating the shapes. Therefore bf.normal already points from A toward B!
    const Vec3 normalAtoB = bf.normal;
    out.normal = normalAtoB;

    // Barycentric coordinates of origin projected onto triangle (va, vb, vc)
    const Vec3 va = verts[bf.a].p;
    const Vec3 vb = verts[bf.b].p;
    const Vec3 vc = verts[bf.c].p;
    const Vec3 proj = bf.normal * bf.dist;
    const Vec3 v0 = vb - va;
    const Vec3 v1 = vc - va;
    const Vec3 v2 = proj - va;
    const float d00 = v0.dot(v0);
    const float d01 = v0.dot(v1);
    const float d11 = v1.dot(v1);
    const float d20 = v2.dot(v0);
    const float d21 = v2.dot(v1);
    const float denom = d00 * d11 - d01 * d01;
    float bw = 1.0f / 3.0f, bu = 1.0f / 3.0f, bv = 1.0f / 3.0f;
    if (math::abs(denom) > math::kSmallEpsilon) {
        bu = math::clamp((d11 * d20 - d01 * d21) / denom, 0.0f, 1.0f);
        bv = math::clamp((d00 * d21 - d01 * d20) / denom, 0.0f, 1.0f);
        bw = math::clamp(1.0f - bu - bv, 0.0f, 1.0f);
        const float sum = bw + bu + bv;
        if (sum > math::kSmallEpsilon) {
            bw /= sum; bu /= sum; bv /= sum;
        }
    }

    ContactPoint cp{};
    cp.worldPointA = verts[bf.a].pA * bw + verts[bf.b].pA * bu + verts[bf.c].pA * bv;
    cp.worldPointB = verts[bf.a].pB * bw + verts[bf.b].pB * bu + verts[bf.c].pB * bv;
    cp.localPointA = tfA.inverseTransformPoint(cp.worldPointA);
    cp.localPointB = tfB.inverseTransformPoint(cp.worldPointB);
    cp.separation = -bf.dist;
    cp.featureId = 0x6000u;
    out.addPoint(cp);

    // Perturbed support sampling for stable multi-point contact on flat convex faces (e.g. Cylinder/ConvexHull on Box)
    if (shapeA.type() != ShapeType::Sphere && shapeB.type() != ShapeType::Sphere) {
        Vec3 t1, t2;
        computeOrthonormalBasis(normalAtoB, t1, t2);
        const float eps = 0.04f;
        const Vec3 pertDirs[4] = {
            (normalAtoB + t1 * eps).normalized(),
            (normalAtoB - t1 * eps).normalized(),
            (normalAtoB + t2 * eps).normalized(),
            (normalAtoB - t2 * eps).normalized(),
        };
        for (int k = 0; k < 4; ++k) {
            const Vec3 pA = tfA.transformPoint(shapeA.support(tfA.inverseTransformDir(pertDirs[k])));
            const Vec3 pB = tfB.transformPoint(shapeB.support(tfB.inverseTransformDir(-pertDirs[k])));
            const float sep = (pB - pA).dot(normalAtoB);
            if (sep <= specDist && sep >= -bf.dist - 0.05f) {
                ContactPoint pcp{};
                pcp.worldPointA = pA;
                pcp.worldPointB = pA + normalAtoB * sep;
                pcp.localPointA = tfA.inverseTransformPoint(pcp.worldPointA);
                pcp.localPointB = tfB.inverseTransformPoint(pcp.worldPointB);
                pcp.separation = sep;
                pcp.featureId = 0x6001u + static_cast<uint32_t>(k);
                out.addPoint(pcp);
            }
        }
    }

    return true;
}

class LocalTriangleShape final : public Shape {
public:
    Vec3 v0, v1, v2;
    LocalTriangleShape(const Vec3& a, const Vec3& b, const Vec3& c) noexcept : v0(a), v1(b), v2(c) {}
    ShapeType type() const noexcept override { return ShapeType::ConvexHull; }
    bool isConvex() const noexcept override { return true; }
    Aabb3f localBounds() const noexcept override {
        Aabb3f b = Aabb3f::empty();
        b.expand(v0); b.expand(v1); b.expand(v2);
        return b;
    }
    Vec3 support(const Vec3& dir) const noexcept override {
        const float d0 = v0.dot(dir), d1 = v1.dot(dir), d2 = v2.dot(dir);
        if (d0 >= d1 && d0 >= d2) return v0;
        return (d1 >= d2) ? v1 : v2;
    }
    MassProperties computeMassProperties(float) const noexcept override { return {}; }
    bool raycastLocal(const Vec3&, const Vec3&, float, LocalRayHit&, CpuBackend, const LocalAlphaTestFn&) const override {
        return false;
    }
};

// Closest point on triangle (v0, v1, v2) to p, plus feature classification:
// featureMask: 0 = interior face, 1 = edge0(v0,v1), 2 = edge1(v1,v2), 4 = edge2(v2,v0), 3/5/6 = vertex
Vec3 closestPointOnTriangle(
    const Vec3& p,
    const Vec3& a,
    const Vec3& b,
    const Vec3& c,
    uint8_t& outFeatureMask) noexcept {
    const Vec3 ab = b - a;
    const Vec3 ac = c - a;
    const Vec3 ap = p - a;
    const float d1 = ab.dot(ap);
    const float d2 = ac.dot(ap);
    if (d1 <= 0.0f && d2 <= 0.0f) { outFeatureMask = 0x5u; return a; } // vertex a (edges 0 & 2)

    const Vec3 bp = p - b;
    const float d3 = ab.dot(bp);
    const float d4 = ac.dot(bp);
    if (d3 >= 0.0f && d4 <= d3) { outFeatureMask = 0x3u; return b; } // vertex b (edges 0 & 1)

    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        const float v = d1 / (d1 - d3);
        outFeatureMask = 0x1u; // edge 0 (a,b)
        return a + ab * v;
    }

    const Vec3 cp = p - c;
    const float d5 = ab.dot(cp);
    const float d6 = ac.dot(cp);
    if (d6 >= 0.0f && d5 <= d6) { outFeatureMask = 0x6u; return c; } // vertex c (edges 1 & 2)

    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        const float w = d2 / (d2 - d6);
        outFeatureMask = 0x4u; // edge 2 (c,a)
        return a + ac * w;
    }

    const float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
        const float w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        outFeatureMask = 0x2u; // edge 1 (b,c)
        return b + (c - b) * w;
    }

    const float denom = 1.0f / (va + vb + vc);
    const float v = vb * denom;
    const float w = vc * denom;
    outFeatureMask = 0u; // interior face
    return a + ab * v + ac * w;
}

bool collideConvexTriangle(
    const Shape& convex,
    const Transform& tfC,
    const Vec3& v0,
    const Vec3& v1,
    const Vec3& v2,
    uint8_t activeEdges,
    uint32_t triIdx,
    const Transform& tfMesh,
    float specDist,
    ContactManifold& out) {
    const Vec3 w0 = tfMesh.transformPoint(v0);
    const Vec3 w1 = tfMesh.transformPoint(v1);
    const Vec3 w2 = tfMesh.transformPoint(v2);
    const Vec3 triNormal = (w1 - w0).cross(w2 - w0).normalized();
    if (triNormal.lengthSq() <= math::kSmallEpsilon) {
        return false;
    }

    // Fast exact analytical path for Sphere vs Triangle with Anti-Ghost Active Edge Filtering!
    if (convex.type() == ShapeType::Sphere) {
        const auto& sph = static_cast<const SphereShape&>(convex);
        uint8_t featureMask = 0;
        const Vec3 closest = closestPointOnTriangle(tfC.position, w0, w1, w2, featureMask);
        const Vec3 delta = tfC.position - closest;
        const float distSq = delta.lengthSq();
        const float maxD = sph.radius() + specDist;
        if (distSq > maxD * maxD) {
            return false;
        }
        const float dist = std::sqrt(distSq);
        // Normal from Triangle (B) to Sphere (A) is delta/dist; we want A->B so -delta/dist
        Vec3 pushNormalFromTri = (dist > math::kEpsilon) ? (delta * (1.0f / dist)) : triNormal;
        float sep = dist - sph.radius();

        // Anti-Ghost Edge Filter: if touching an inactive internal edge (or vertex whose touched edges are inactive)
        // on the front side of the triangle, snap normal to triangle face normal to eliminate seam tripping!
        const bool isGhostFeature = (featureMask != 0) && ((featureMask & activeEdges) == 0);
        const float signedPlaneDist = (tfC.position - w0).dot(triNormal);
        if (isGhostFeature && signedPlaneDist >= -sph.radius() * 0.5f) {
            pushNormalFromTri = triNormal;
            sep = signedPlaneDist - sph.radius();
            if (sep > specDist) return false;
        } else if (pushNormalFromTri.dot(triNormal) < 0.0f && signedPlaneDist > -0.05f) {
            pushNormalFromTri = triNormal;
        }

        out.normal = -pushNormalFromTri; // points from A(convex) toward B(triangle)
        ContactPoint cp{};
        cp.worldPointA = tfC.position + out.normal * sph.radius();
        cp.worldPointB = closest;
        cp.localPointA = tfC.inverseTransformPoint(cp.worldPointA);
        cp.localPointB = tfMesh.inverseTransformPoint(cp.worldPointB);
        cp.separation = sep;
        cp.featureId = 0x700000u + triIdx;
        out.addPoint(cp);
        return true;
    }

    // General convex (Box, Capsule, Cylinder, ConvexHull) vs Triangle via GJK/EPA + Anti-Ghost Filter
    LocalTriangleShape triShape(w0, w1, w2);
    ContactManifold m{};
    if (!collideConvexGjkEpa(convex, tfC, triShape, Transform::identity(), specDist, m)) {
        return false;
    }

    // Anti-Ghost Edge Filtering: if normal deviates from -triNormal (facing into triangle) and contact lies
    // near an inactive edge while convex center is on front side of triangle, snap normal to -triNormal!
    const float centerPlaneDist = (tfC.position - w0).dot(triNormal);
    if (centerPlaneDist > 0.0f && activeEdges != 0x7u) {
        const float align = (-m.normal).dot(triNormal);
        if (align < 0.995f) {
            // Check if contact point B is close to an inactive edge
            uint8_t fMask = 0;
            (void)closestPointOnTriangle(m.points[0].worldPointB, w0, w1, w2, fMask);
            const Vec3 pB = m.points[0].worldPointB;
            const Vec3 edgesStart[3] = {w0, w1, w2};
            const Vec3 edgesEnd[3] = {w1, w2, w0};
            bool nearInactive = (fMask != 0 && (fMask & activeEdges) == 0);
            for (int e = 0; e < 3 && !nearInactive; ++e) {
                if ((activeEdges & (1u << e)) != 0) continue;
                const Vec3 ab = edgesEnd[e] - edgesStart[e];
                const float abSq = ab.lengthSq();
                if (abSq <= math::kSmallEpsilon) continue;
                const float t = math::clamp((pB - edgesStart[e]).dot(ab) / abSq, 0.0f, 1.0f);
                const Vec3 q = edgesStart[e] + ab * t;
                if ((pB - q).lengthSq() < 0.02f * 0.02f) {
                    nearInactive = true;
                }
            }
            if (nearInactive) {
                // Project deepest support point of convex along -triNormal onto triangle plane
                const Vec3 deepestA = tfC.transformPoint(convex.support(tfC.inverseTransformDir(-triNormal)));
                const float planeSep = (deepestA - w0).dot(triNormal);
                if (planeSep > specDist) {
                    return false;
                }
                m.normal = -triNormal;
                for (uint8_t i = 0; i < m.pointCount; ++i) {
                    m.points[i].separation = (m.points[i].worldPointA - w0).dot(triNormal);
                    m.points[i].worldPointB = m.points[i].worldPointA - triNormal * m.points[i].separation;
                    m.points[i].localPointB = tfMesh.inverseTransformPoint(m.points[i].worldPointB);
                }
            }
        }
    }

    for (uint8_t i = 0; i < m.pointCount; ++i) {
        m.points[i].localPointB = tfMesh.inverseTransformPoint(m.points[i].worldPointB);
        m.points[i].featureId = (triIdx << 4) | i;
    }
    out = m;
    return true;
}

bool collideConvexPair(
    const Shape& shapeA,
    const Transform& tfA,
    const Shape& shapeB,
    const Transform& tfB,
    float specDist,
    ContactManifold& out) {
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
    return collideConvexGjkEpa(shapeA, tfA, shapeB, tfB, specDist, out);
}

} // namespace

void collideShapes(
    const Shape& shapeA,
    const Transform& tfA,
    const Shape& shapeB,
    const Transform& tfB,
    float specDist,
    std::vector<ContactManifold>& outManifolds) {
    // 1. Compound decomposition
    if (shapeA.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(shapeA);
        for (const auto& sub : comp.children()) {
            if (!sub.shape) continue;
            collideShapes(*sub.shape, tfA * sub.localTransform, shapeB, tfB, specDist, outManifolds);
        }
        return;
    }
    if (shapeB.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(shapeB);
        for (const auto& sub : comp.children()) {
            if (!sub.shape) continue;
            collideShapes(shapeA, tfA, *sub.shape, tfB * sub.localTransform, specDist, outManifolds);
        }
        return;
    }

    // 2. Convex vs Convex
    if (shapeA.isConvex() && shapeB.isConvex()) {
        ContactManifold m{};
        if (collideConvexPair(shapeA, tfA, shapeB, tfB, specDist, m)) {
            outManifolds.push_back(m);
        }
        return;
    }

    // 3. Convex vs TriangleMesh
    if (shapeA.isConvex() && shapeB.type() == ShapeType::TriangleMesh) {
        const auto& mesh = static_cast<const TriangleMeshShape&>(shapeB);
        const Transform aInMesh = tfB.inverse() * tfA;
        const Aabb3f qBox = shapeA.localBounds().transformed(aInMesh).expanded(specDist);

        std::vector<uint32_t> triIndices;
        mesh.queryAabbLocal(qBox, [&](uint32_t ti) { triIndices.push_back(ti); });
        std::sort(triIndices.begin(), triIndices.end());

        for (uint32_t ti : triIndices) {
            const auto& tri = mesh.triangles()[ti];
            ContactManifold m{};
            if (collideConvexTriangle(
                    shapeA, tfA,
                    mesh.vertices()[tri.i0], mesh.vertices()[tri.i1], mesh.vertices()[tri.i2],
                    tri.activeEdges, ti, tfB, specDist, m)) {
                outManifolds.push_back(m);
            }
        }
        return;
    }
    if (shapeA.type() == ShapeType::TriangleMesh && shapeB.isConvex()) {
        const size_t before = outManifolds.size();
        collideShapes(shapeB, tfB, shapeA, tfA, specDist, outManifolds);
        for (size_t i = before; i < outManifolds.size(); ++i) {
            flipManifold(outManifolds[i]);
        }
        return;
    }

    // 4. Convex vs HeightField
    if (shapeA.isConvex() && shapeB.type() == ShapeType::HeightField) {
        const auto& hf = static_cast<const HeightFieldShape&>(shapeB);
        const Transform aInHf = tfB.inverse() * tfA;
        const Aabb3f qBox = shapeA.localBounds().transformed(aInHf).expanded(specDist);
        hf.queryAabbLocal(qBox, [&](const Vec3& v0, const Vec3& v1, const Vec3& v2, uint32_t triId) {
            ContactManifold m{};
            // Heightfield internal edges are smooth/inactive on flat cells (use 0 active edges to avoid seams)
            if (collideConvexTriangle(shapeA, tfA, v0, v1, v2, 0u, triId, tfB, specDist, m)) {
                outManifolds.push_back(m);
            }
        });
        return;
    }
    if (shapeA.type() == ShapeType::HeightField && shapeB.isConvex()) {
        const size_t before = outManifolds.size();
        collideShapes(shapeB, tfB, shapeA, tfA, specDist, outManifolds);
        for (size_t i = before; i < outManifolds.size(); ++i) {
            flipManifold(outManifolds[i]);
        }
        return;
    }
}

} // namespace cyphys
