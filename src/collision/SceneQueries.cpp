#include "cyphys/collision/SceneQueries.h"
#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/TriangleMeshShape.h"

#include <algorithm>
#include <cmath>

namespace cyphys {

namespace {

Aabb3d computeEntryWorldBounds(const QueryBodyEntry& entry) noexcept {
    Aabb3f combined = Aabb3f::empty();
    if (entry.simpleShape) combined.expand(entry.simpleShape->localBounds());
    if (entry.complexShape) combined.expand(entry.complexShape->localBounds());
    if (entry.visibilityShape) combined.expand(entry.visibilityShape->localBounds());
    if (!combined.isValid()) {
        combined = Aabb3f::fromCenterExtents(Vec3::zero(), {0.01f, 0.01f, 0.01f});
    }
    return entry.transform.transformAabb(combined);
}

// GJK-based conservative sphere/convex overlap test in local frame (fast & exact for convex shapes).
bool convexOverlapLocal(
    const Shape& shapeA,
    const Transform& tfA,
    const Shape& shapeB,
    const Transform& tfB) noexcept {
    auto supportMinkowski = [&](const Vec3& dirWorld) -> Vec3 {
        const Vec3 dirA = tfA.inverseTransformDir(dirWorld);
        const Vec3 dirB = tfB.inverseTransformDir(-dirWorld);
        const Vec3 pA = tfA.transformPoint(shapeA.support(dirA));
        const Vec3 pB = tfB.transformPoint(shapeB.support(dirB));
        return pA - pB;
    };

    Vec3 dir = tfA.position - tfB.position;
    if (dir.lengthSq() <= math::kSmallEpsilon) {
        dir = Vec3::unitX();
    }

    Vec3 simplex[4];
    int count = 0;
    simplex[count++] = supportMinkowski(dir);
    dir = -simplex[0];

    for (int iter = 0; iter < 32; ++iter) {
        if (dir.lengthSq() <= math::kSmallEpsilon) {
            return true;
        }
        const Vec3 a = supportMinkowski(dir);
        if (a.dot(dir) < 0.0f) {
            return false;
        }
        simplex[count++] = a;

        if (count == 2) {
            const Vec3 b = simplex[0];
            const Vec3 ab = b - a;
            const Vec3 ao = -a;
            if (ab.dot(ao) > 0.0f) {
                dir = ab.cross(ao).cross(ab);
                if (dir.lengthSq() <= math::kSmallEpsilon) {
                    return true;
                }
            } else {
                simplex[0] = a;
                count = 1;
                dir = ao;
            }
        } else if (count == 3) {
            const Vec3 b = simplex[1];
            const Vec3 c = simplex[0];
            const Vec3 ab = b - a;
            const Vec3 ac = c - a;
            const Vec3 ao = -a;
            const Vec3 abc = ab.cross(ac);

            if (abc.cross(ac).dot(ao) > 0.0f) {
                if (ac.dot(ao) > 0.0f) {
                    simplex[1] = a;
                    count = 2;
                    dir = ac.cross(ao).cross(ac);
                } else {
                    simplex[0] = b;
                    simplex[1] = a;
                    count = 2;
                    dir = ab.cross(ao).cross(ab);
                }
            } else if (ab.cross(abc).dot(ao) > 0.0f) {
                simplex[0] = b;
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
            const Vec3 b = simplex[2];
            const Vec3 c = simplex[1];
            const Vec3 d = simplex[0];
            const Vec3 ab = b - a;
            const Vec3 ac = c - a;
            const Vec3 ad = d - a;
            const Vec3 ao = -a;

            const Vec3 abc = ab.cross(ac);
            const Vec3 acd = ac.cross(ad);
            const Vec3 adb = ad.cross(ab);

            if (abc.dot(ao) > 0.0f) {
                simplex[0] = c;
                simplex[1] = b;
                simplex[2] = a;
                count = 3;
                dir = abc;
            } else if (acd.dot(ao) > 0.0f) {
                simplex[0] = d;
                simplex[1] = c;
                simplex[2] = a;
                count = 3;
                dir = acd;
            } else if (adb.dot(ao) > 0.0f) {
                simplex[0] = b;
                simplex[1] = d;
                simplex[2] = a;
                count = 3;
                dir = adb;
            } else {
                return true;
            }
        }
    }
    return false;
}

class TriangleProxyShape final : public Shape {
public:
    Vec3 v0, v1, v2;
    TriangleProxyShape(const Vec3& a, const Vec3& b, const Vec3& c) noexcept : v0(a), v1(b), v2(c) {}
    ShapeType type() const noexcept override { return ShapeType::ConvexHull; }
    bool isConvex() const noexcept override { return true; }
    Aabb3f localBounds() const noexcept override {
        Aabb3f b = Aabb3f::empty();
        b.expand(v0);
        b.expand(v1);
        b.expand(v2);
        return b;
    }
    Vec3 support(const Vec3& dir) const noexcept override {
        const float d0 = v0.dot(dir);
        const float d1 = v1.dot(dir);
        const float d2 = v2.dot(dir);
        if (d0 >= d1 && d0 >= d2) return v0;
        return (d1 >= d2) ? v1 : v2;
    }
    MassProperties computeMassProperties(float) const noexcept override { return {}; }
    bool raycastLocal(const Vec3&, const Vec3&, float, LocalRayHit&, CpuBackend, const LocalAlphaTestFn&) const override {
        return false;
    }
};

bool shapeOverlapLocal(
    const Shape& queryShape,
    const Transform& tfQ,
    const Shape& targetShape,
    const Transform& tfT,
    uint32_t& outSubIndex) {
    outSubIndex = 0;
    if (queryShape.isConvex() && targetShape.isConvex()) {
        return convexOverlapLocal(queryShape, tfQ, targetShape, tfT);
    }

    if (targetShape.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(targetShape);
        for (size_t i = 0; i < comp.children().size(); ++i) {
            const auto& c = comp.children()[i];
            if (!c.shape) continue;
            uint32_t dummy = 0;
            if (shapeOverlapLocal(queryShape, tfQ, *c.shape, tfT * c.localTransform, dummy)) {
                outSubIndex = static_cast<uint32_t>(i);
                return true;
            }
        }
        return false;
    }

    if (targetShape.type() == ShapeType::TriangleMesh && queryShape.isConvex()) {
        const auto& mesh = static_cast<const TriangleMeshShape&>(targetShape);
        const Transform qInMesh = tfT.inverse() * tfQ;
        const Aabb3f qBox = queryShape.localBounds().transformed(qInMesh);
        bool hit = false;
        mesh.queryAabbLocal(qBox, [&](uint32_t triIdx) {
            if (hit) return;
            const auto& tri = mesh.triangles()[triIdx];
            TriangleProxyShape tp{mesh.vertices()[tri.i0], mesh.vertices()[tri.i1], mesh.vertices()[tri.i2]};
            if (convexOverlapLocal(queryShape, qInMesh, tp, Transform::identity())) {
                hit = true;
                outSubIndex = triIdx;
            }
        });
        return hit;
    }

    if (targetShape.type() == ShapeType::HeightField && queryShape.isConvex()) {
        const auto& hf = static_cast<const HeightFieldShape&>(targetShape);
        const Transform qInHf = tfT.inverse() * tfQ;
        const Aabb3f qBox = queryShape.localBounds().transformed(qInHf);
        bool hit = false;
        hf.queryAabbLocal(qBox, [&](const Vec3& v0, const Vec3& v1, const Vec3& v2, uint32_t triId) {
            if (hit) return;
            TriangleProxyShape tp{v0, v1, v2};
            if (convexOverlapLocal(queryShape, qInHf, tp, Transform::identity())) {
                hit = true;
                outSubIndex = triId;
            }
        });
        return hit;
    }

    return queryShape.localBounds().transformed(tfQ).overlaps(targetShape.localBounds().transformed(tfT));
}

// Conservative bisection / GJK sweep for convex shape against any target shape in island-local space.
bool sweepShapeLocal(
    const Shape& castShape,
    const Transform& startTf,
    const Vec3& disp,
    const Shape& targetShape,
    const Transform& targetTf,
    float maxFraction,
    float& outFraction,
    Vec3& outPoint,
    Vec3& outNormal,
    uint32_t& outSubIndex) {
    uint32_t sub = 0;
    if (shapeOverlapLocal(castShape, startTf, targetShape, targetTf, sub)) {
        outFraction = 0.0f;
        outPoint = startTf.position;
        outNormal = (-disp).normalized(Vec3::unitY());
        outSubIndex = sub;
        return true;
    }

    const float dispLen = disp.length();
    if (dispLen <= math::kSmallEpsilon) {
        return false;
    }

    // Coarse marching scaled to castShape minimum extent, refined via binary search to 1e-4 precision.
    const Vec3 ext = castShape.localBounds().extents();
    const float minExtent = math::max(math::min(ext.x, math::min(ext.y, ext.z)), 0.05f);
    const int steps = (std::max)(8, (std::min)(256, static_cast<int>(std::ceil((dispLen * maxFraction) / (minExtent * 0.5f)))));
    const float dt = maxFraction / static_cast<float>(steps);

    float prevT = 0.0f;
    for (int s = 1; s <= steps; ++s) {
        const float curT = (std::min)(maxFraction, static_cast<float>(s) * dt);
        const Transform curTf{startTf.position + disp * curT, startTf.rotation};
        if (shapeOverlapLocal(castShape, curTf, targetShape, targetTf, sub)) {
            float lo = prevT;
            float hi = curT;
            uint32_t hitSub = sub;
            for (int b = 0; b < 14; ++b) {
                const float mid = 0.5f * (lo + hi);
                const Transform midTf{startTf.position + disp * mid, startTf.rotation};
                uint32_t midSub = 0;
                if (shapeOverlapLocal(castShape, midTf, targetShape, targetTf, midSub)) {
                    hi = mid;
                    hitSub = midSub;
                } else {
                    lo = mid;
                }
            }
            outFraction = hi;
            const Vec3 hitCenter = startTf.position + disp * hi;
            outPoint = hitCenter + castShape.support(startTf.inverseTransformDir(disp));
            // Estimate surface normal by central finite difference around impact or raycast probe
            LocalRayHit probe{};
            const Vec3 localO = targetTf.inverseTransformPoint(startTf.position + disp * lo);
            const Vec3 localD = targetTf.inverseTransformDir(disp.normalized(Vec3::unitX()));
            if (targetShape.raycastLocal(localO, localD, dispLen + 2.0f * ext.length(), probe)) {
                outNormal = targetTf.transformDir(probe.normal).normalized(Vec3::unitY());
                outPoint = targetTf.transformPoint(localO + localD * probe.t);
            } else {
                outNormal = (-disp).normalized(Vec3::unitY());
            }
            outSubIndex = hitSub;
            return true;
        }
        prevT = curT;
    }
    return false;
}

} // namespace

void SceneQueries::upsertBody(const QueryBodyEntry& entry) {
    entries_[entry.bodyId.packed()] = entry;
    broadPhase_.update(entry.layer, entry.bodyId, computeEntryWorldBounds(entry));
}

void SceneQueries::removeBody(BodyId id) {
    const auto it = entries_.find(id.packed());
    if (it != entries_.end()) {
        broadPhase_.remove(it->second.layer, id);
        entries_.erase(it);
    }
}

void SceneQueries::clear() {
    broadPhase_.clear();
    entries_.clear();
}

const Shape* SceneQueries::selectShape(const QueryBodyEntry& entry, QueryComplexity complexity) const noexcept {
    switch (complexity) {
    case QueryComplexity::Simple:
        return entry.simpleShape.get();
    case QueryComplexity::Complex:
        return entry.complexShape ? entry.complexShape.get() : entry.simpleShape.get();
    case QueryComplexity::Visibility:
        if (entry.visibilityShape) return entry.visibilityShape.get();
        if (entry.complexShape && (entry.complexShape->flags() & ShapeFlag_VisibilityCollision) != 0) {
            return entry.complexShape.get();
        }
        if (entry.simpleShape && (entry.simpleShape->flags() & ShapeFlag_VisibilityCollision) != 0) {
            return entry.simpleShape.get();
        }
        return nullptr;
    case QueryComplexity::Any:
        if (entry.complexShape) return entry.complexShape.get();
        if (entry.simpleShape) return entry.simpleShape.get();
        return entry.visibilityShape.get();
    }
    return nullptr;
}

bool SceneQueries::raycast(
    const WorldPos& origin,
    const Vec3& direction,
    float maxDistance,
    const QueryFilter& queryFilter,
    RaycastHit& outHit) const {
    const Vec3 dirNorm = direction.normalized();
    if (dirNorm.lengthSq() <= math::kSmallEpsilon || maxDistance <= 0.0f) {
        return false;
    }

    std::vector<std::pair<double, BodyId>> candidates;
    broadPhase_.queryRay(
        queryFilter.layerMask,
        origin,
        Vec3d(dirNorm),
        static_cast<double>(maxDistance),
        [&](BodyId id, double tMin) {
            if (id != queryFilter.ignoreBody) {
                candidates.emplace_back(tMin, id);
            }
        });

    std::sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) {
        if (a.first != b.first) return a.first < b.first;
        return a.second < b.second;
    });

    bool hit = false;
    float bestT = maxDistance;
    RaycastHit best{};

    for (const auto& [candTMin, id] : candidates) {
        if (candTMin > static_cast<double>(bestT)) {
            break;
        }
        const auto it = entries_.find(id.packed());
        if (it == entries_.end()) {
            continue;
        }
        const QueryBodyEntry& entry = it->second;
        if (CollisionFilter::evaluatePair(queryFilter.filter, entry.filter) == CollisionResponse::Ignore) {
            continue;
        }
        const Shape* shape = selectShape(entry, queryFilter.complexity);
        if (!shape) {
            continue;
        }

        const Vec3 localO = entry.transform.inverseTransformPointFloat(origin);
        const Vec3 localD = entry.transform.rotation.rotateInv(dirNorm);

        LocalAlphaTestFn localAlpha;
        if (queryFilter.alphaTest) {
            localAlpha = [&](uint32_t triIndex, uint16_t matSlot, float u, float v) {
                return queryFilter.alphaTest(id, triIndex, matSlot, u, v);
            };
        }

        LocalRayHit localHit{};
        if (shape->raycastLocal(localO, localD, bestT, localHit, queryFilter.simdBackend, localAlpha)) {
            if (!hit || localHit.t < bestT || (localHit.t == bestT && id < best.bodyId)) {
                bestT = localHit.t;
                best.bodyId = id;
                best.distance = localHit.t;
                best.position = origin + Vec3d(dirNorm) * static_cast<double>(localHit.t);
                best.normal = entry.transform.rotation.rotate(localHit.normal).normalized(Vec3::unitY());
                best.subIndex = localHit.subIndex;
                best.materialSlotId = localHit.materialSlotId;
                best.uvU = localHit.uvU;
                best.uvV = localHit.uvV;
                hit = true;
            }
        }
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

void SceneQueries::raycastAll(
    const WorldPos& origin,
    const Vec3& direction,
    float maxDistance,
    const QueryFilter& queryFilter,
    std::vector<RaycastHit>& outHits) const {
    outHits.clear();
    const Vec3 dirNorm = direction.normalized();
    if (dirNorm.lengthSq() <= math::kSmallEpsilon || maxDistance <= 0.0f) {
        return;
    }

    std::vector<BodyId> candidates;
    broadPhase_.queryRay(
        queryFilter.layerMask,
        origin,
        Vec3d(dirNorm),
        static_cast<double>(maxDistance),
        [&](BodyId id, double) {
            if (id != queryFilter.ignoreBody) {
                candidates.push_back(id);
            }
        });

    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

    for (BodyId id : candidates) {
        const auto it = entries_.find(id.packed());
        if (it == entries_.end()) continue;
        const QueryBodyEntry& entry = it->second;
        if (CollisionFilter::evaluatePair(queryFilter.filter, entry.filter) == CollisionResponse::Ignore) {
            continue;
        }
        const Shape* shape = selectShape(entry, queryFilter.complexity);
        if (!shape) continue;

        const Vec3 localO = entry.transform.inverseTransformPointFloat(origin);
        const Vec3 localD = entry.transform.rotation.rotateInv(dirNorm);
        LocalAlphaTestFn localAlpha;
        if (queryFilter.alphaTest) {
            localAlpha = [&](uint32_t triIndex, uint16_t matSlot, float u, float v) {
                return queryFilter.alphaTest(id, triIndex, matSlot, u, v);
            };
        }
        LocalRayHit localHit{};
        if (shape->raycastLocal(localO, localD, maxDistance, localHit, queryFilter.simdBackend, localAlpha)) {
            RaycastHit h{};
            h.bodyId = id;
            h.distance = localHit.t;
            h.position = origin + Vec3d(dirNorm) * static_cast<double>(localHit.t);
            h.normal = entry.transform.rotation.rotate(localHit.normal).normalized(Vec3::unitY());
            h.subIndex = localHit.subIndex;
            h.materialSlotId = localHit.materialSlotId;
            h.uvU = localHit.uvU;
            h.uvV = localHit.uvV;
            outHits.push_back(h);
        }
    }

    std::sort(outHits.begin(), outHits.end(), [](const RaycastHit& a, const RaycastHit& b) {
        if (a.distance != b.distance) return a.distance < b.distance;
        return a.bodyId < b.bodyId;
    });
}

bool SceneQueries::shapeCast(
    const Shape& castShape,
    const WorldTransform& startTransform,
    const Vec3& direction,
    float maxDistance,
    const QueryFilter& queryFilter,
    ShapeCastHit& outHit) const {
    const Vec3 dirNorm = direction.normalized();
    if (dirNorm.lengthSq() <= math::kSmallEpsilon || maxDistance <= 0.0f) {
        return false;
    }

    const Vec3 disp = dirNorm * maxDistance;
    const WorldTransform endTransform{startTransform.position + Vec3d(disp), startTransform.rotation};
    Aabb3d sweepBox = startTransform.transformAabb(castShape.localBounds());
    sweepBox.expand(endTransform.transformAabb(castShape.localBounds()));

    std::vector<BodyId> candidates;
    broadPhase_.queryAabb(queryFilter.layerMask, sweepBox, [&](BodyId id) {
        if (id != queryFilter.ignoreBody) {
            candidates.push_back(id);
        }
    });
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

    const IslandFrame frame{startTransform.position};
    const Transform localStart = frame.toLocal(startTransform);

    bool hit = false;
    float bestFrac = 1.0f;
    ShapeCastHit best{};

    for (BodyId id : candidates) {
        const auto it = entries_.find(id.packed());
        if (it == entries_.end()) continue;
        const QueryBodyEntry& entry = it->second;
        if (CollisionFilter::evaluatePair(queryFilter.filter, entry.filter) == CollisionResponse::Ignore) {
            continue;
        }
        const Shape* targetShape = selectShape(entry, queryFilter.complexity);
        if (!targetShape) continue;

        const Transform localTarget = frame.toLocal(entry.transform);
        float frac = 1.0f;
        Vec3 pt = Vec3::zero();
        Vec3 norm = Vec3::unitY();
        uint32_t sub = 0;
        if (sweepShapeLocal(castShape, localStart, disp, *targetShape, localTarget, bestFrac, frac, pt, norm, sub)) {
            if (!hit || frac < bestFrac || (frac == bestFrac && id < best.bodyId)) {
                bestFrac = frac;
                best.bodyId = id;
                best.fraction = frac;
                best.position = frame.toWorld(pt);
                best.normal = norm;
                best.subIndex = sub;
                hit = true;
            }
        }
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

void SceneQueries::overlap(
    const Shape& queryShape,
    const WorldTransform& transform,
    const QueryFilter& queryFilter,
    std::vector<OverlapHit>& outHits) const {
    outHits.clear();
    const Aabb3d queryBox = transform.transformAabb(queryShape.localBounds());

    std::vector<BodyId> candidates;
    broadPhase_.queryAabb(queryFilter.layerMask, queryBox, [&](BodyId id) {
        if (id != queryFilter.ignoreBody) {
            candidates.push_back(id);
        }
    });
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

    const IslandFrame frame{transform.position};
    const Transform localQ = frame.toLocal(transform);

    for (BodyId id : candidates) {
        const auto it = entries_.find(id.packed());
        if (it == entries_.end()) continue;
        const QueryBodyEntry& entry = it->second;
        if (CollisionFilter::evaluatePair(queryFilter.filter, entry.filter) == CollisionResponse::Ignore) {
            continue;
        }
        const Shape* targetShape = selectShape(entry, queryFilter.complexity);
        if (!targetShape) continue;

        uint32_t sub = 0;
        if (shapeOverlapLocal(queryShape, localQ, *targetShape, frame.toLocal(entry.transform), sub)) {
            outHits.push_back(OverlapHit{id, sub});
        }
    }
}

} // namespace cyphys
