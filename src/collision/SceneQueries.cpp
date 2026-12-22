#include <CyInsightLib/Macros.hpp>
#include "cyphys/collision/SceneQueries.h"
#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/Gjk.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/TriangleMeshShape.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include "collision/CompoundFrames.h"

namespace cyphys {

namespace {

constexpr uint32_t kNoChild = 0xFFFFFFFFu;

cyskalyr::DAabb computeEntryWorldBounds(const QueryBodyEntry& entry) noexcept {
    cyskalyr::Aabb combined = cyskalyr::Aabb::empty();
    if (entry.simpleShape) combined.expand(entry.simpleShape->localBounds());
    if (entry.complexShape) combined.expand(entry.complexShape->localBounds());
    if (entry.visibilityShape) combined.expand(entry.visibilityShape->localBounds());
    if (combined.isEmpty()) {
        combined = cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {1.0f, 1.0f, 1.0f});
    }
    return cyskalyr::transformed(entry.transform, combined);
}

// ----------------------------------------------------------------------------
// Per-thread reusable scratch (no per-call heap allocation once warmed up). A lease that finds the scratch
// already in use (re-entrant call on the same thread) falls back to a private local vector.
// ----------------------------------------------------------------------------
template <typename T>
struct ScratchVector {
    std::vector<T> data;
    bool inUse = false;
};

template <typename T>
class ScratchLease {
public:
    explicit ScratchLease(ScratchVector<T>& s) noexcept : scratch_(s.inUse ? nullptr : &s) {
        if (scratch_) {
            scratch_->inUse = true;
            scratch_->data.clear();
        }
    }
    ~ScratchLease() {
        if (scratch_) scratch_->inUse = false;
    }
    ScratchLease(const ScratchLease&) = delete;
    ScratchLease& operator=(const ScratchLease&) = delete;

    [[nodiscard]] std::vector<T>& get() noexcept { return scratch_ ? scratch_->data : local_; }

private:
    ScratchVector<T>* scratch_;
    std::vector<T> local_;
};

[[nodiscard]] inline bool isQueryIgnored(const QueryFilter& f, BodyId id) noexcept {
    return id == f.ignoreBody || (f.ignoreFn != nullptr && f.ignoreFn(f.ignoreUser, id));
}

[[nodiscard]] inline bool isTriggerTarget(const QueryBodyEntry& e, const Shape* s) noexcept {
    return e.isTrigger || (s != nullptr && (s->flags() & ShapeFlag_Trigger) != 0u);
}

thread_local ScratchVector<BodyId> tlsBodyCandidates;

// ----------------------------------------------------------------------------
// Overlap
// ----------------------------------------------------------------------------
bool convexOverlap(const GjkConvex& a, const GjkConvex& b) noexcept {
    const float radii = a.radius + b.radius;
    const GjkResult g = gjkDistance(a, b, radii);
    if (g.intersecting) return true;
    if (g.beyondMaxDistance) return false;
    return g.coreDistance <= radii;
}

/// Rounding of a box brought from one frame to another before it is tested against exact bounds, cm.
constexpr float kOverlapMargin = 1e-2f;

/// The triangles of a mesh or a height field whose bounds meet a box, everything in the frame of the shape:
/// fn(the three corners, the index of the triangle).
template <typename Fn>
void trianglesIn(const Shape& shape, const cyskalyr::Aabb& box, Fn&& fn) {
    if (shape.type() == ShapeType::TriangleMesh) {
        const auto& mesh = static_cast<const TriangleMeshShape&>(shape);
        mesh.queryAabbLocal(box, [&](uint32_t index) {
            const auto& tri = mesh.triangles()[index];
            const cyskalyr::Vec3 v[3] = {mesh.vertices()[tri.i0], mesh.vertices()[tri.i1], mesh.vertices()[tri.i2]};
            fn(v, index);
        });
    } else if (shape.type() == ShapeType::HeightField) {
        static_cast<const HeightFieldShape&>(shape).queryAabbLocal(
            box, [&](const cyskalyr::Vec3& a, const cyskalyr::Vec3& b, const cyskalyr::Vec3& c, uint32_t index) {
                const cyskalyr::Vec3 v[3] = {a, b, c};
                fn(v, index);
            });
    }
}

bool convexTouchesTriangles(
    const Shape& convex,
    const cyskalyr::RigidTransform& tfC,
    const Shape& triangles,
    const cyskalyr::RigidTransform& tfT,
    uint32_t& outIndex) {
    const GjkConvex c = GjkConvex::fromShapeCore(convex, tfC);
    const cyskalyr::Aabb box = cyskalyr::transformed(cyskalyr::relativeTo(tfC, tfT), convex.localBounds());
    bool hit = false;
    trianglesIn(triangles, cyskalyr::inflated(box, kOverlapMargin), [&](const cyskalyr::Vec3 (&v)[3], uint32_t index) {
        if (hit) return;
        const cyskalyr::Vec3 w[3] = {cyskalyr::transformPoint(tfT, v[0]), cyskalyr::transformPoint(tfT, v[1]), cyskalyr::transformPoint(tfT, v[2])};
        if (convexOverlap(c, GjkConvex::fromPoints(w, 3))) {
            hit = true;
            outIndex = index;
        }
    });
    return hit;
}

bool shapeOverlapLocal(
    const Shape& queryShape,
    const cyskalyr::RigidTransform& tfQ,
    const Shape& targetShape,
    const cyskalyr::RigidTransform& tfT,
    uint32_t& outSubIndex,
    uint32_t& outChildIndex) {
    outSubIndex = 0;
    if (queryShape.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(queryShape);
        const cyskalyr::Aabb tInComp = cyskalyr::transformed(cyskalyr::relativeTo(tfT, tfQ), targetShape.localBounds());
        uint32_t found = kNoChild; // what the lowest child touches is reported, in whatever order they come
        comp.queryChildren(cyskalyr::inflated(tInComp, kOverlapMargin), [&](uint32_t i) {
            if (i > found) return;
            const auto& c = comp.children()[i];
            uint32_t sub = 0;
            uint32_t child = kNoChild;
            if (shapeOverlapLocal(*c.shape, childPose(tfQ, c.localTransform), targetShape, tfT, sub, child)) {
                found = i;
                outSubIndex = sub;
                outChildIndex = child;
            }
        });
        return found != kNoChild;
    }

    if (queryShape.isConvex() && targetShape.isConvex()) {
        return convexOverlap(GjkConvex::fromShapeCore(queryShape, tfQ), GjkConvex::fromShapeCore(targetShape, tfT));
    }

    if (targetShape.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(targetShape);
        const cyskalyr::Aabb qInComp = cyskalyr::transformed(cyskalyr::relativeTo(tfQ, tfT), queryShape.localBounds());
        uint32_t found = kNoChild;
        comp.queryChildren(cyskalyr::inflated(qInComp, kOverlapMargin), [&](uint32_t i) {
            if (i > found) return;
            const auto& c = comp.children()[i];
            uint32_t sub = 0;
            uint32_t nestedChild = kNoChild;
            if (shapeOverlapLocal(queryShape, tfQ, *c.shape, childPose(tfT, c.localTransform), sub, nestedChild)) {
                found = i;
                outSubIndex = sub;
                outChildIndex = i;
            }
        });
        return found != kNoChild;
    }

    // At least one of the two is made of triangles.
    if (queryShape.isConvex()) {
        return convexTouchesTriangles(queryShape, tfQ, targetShape, tfT, outSubIndex);
    }
    if (targetShape.isConvex()) {
        uint32_t queryTriangle = 0; // of the query shape: not told
        return convexTouchesTriangles(targetShape, tfT, queryShape, tfQ, queryTriangle);
    }
    const cyskalyr::RigidTransform targetInQuery = cyskalyr::relativeTo(tfT, tfQ);
    const cyskalyr::RigidTransform queryInTarget = cyskalyr::relativeTo(tfQ, tfT);
    bool hit = false;
    trianglesIn(queryShape, cyskalyr::inflated(cyskalyr::transformed(targetInQuery, targetShape.localBounds()), kOverlapMargin),
                [&](const cyskalyr::Vec3 (&v)[3], uint32_t) {
        if (hit) return;
        const cyskalyr::Vec3 q[3] = {cyskalyr::transformPoint(queryInTarget, v[0]), cyskalyr::transformPoint(queryInTarget, v[1]),
                                     cyskalyr::transformPoint(queryInTarget, v[2])};
        cyskalyr::Aabb box = cyskalyr::Aabb::empty();
        for (const cyskalyr::Vec3& p : q) box.expand(p);
        trianglesIn(targetShape, cyskalyr::inflated(box, kOverlapMargin), [&](const cyskalyr::Vec3 (&w)[3], uint32_t index) {
            if (!hit && convexOverlap(GjkConvex::fromPoints(q, 3), GjkConvex::fromPoints(w, 3))) {
                hit = true;
                outSubIndex = index;
            }
        });
    });
    return hit;
}

// ----------------------------------------------------------------------------
// Shape cast: conservative advancement on exact GJK distances (pure translation).
// For convex A, B and a linear sweep, d(t) is convex, so the step t += d / (n . disp) never overshoots the
// time of impact; the loop converges to d <= kToiTolerance without any fixed step count.
// ----------------------------------------------------------------------------
constexpr float kToiTolerance = 1e-1f; // cm
constexpr int kToiMaxIterations = 64;

struct SweepState {
    const Shape* castShape = nullptr; // convex
    cyskalyr::RigidTransform start = cyskalyr::RigidTransform::identity();
    cyskalyr::Vec3 disp = cyskalyr::Vec3::zero();
    float dispLen = 0.0f;
    bool hit = false;
    float bestT = 1.0f;
    cyskalyr::Vec3 point = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    uint32_t subIndex = 0;
    uint32_t childIndex = kNoChild;
    uint16_t materialSlotId = 0;
};

// Returns true and the TOI (<= maxT) of the convex cast shape against one convex target proxy.
bool advanceConvex(const SweepState& s, const GjkConvex& target, float maxT, float& outT, cyskalyr::Vec3& outPoint, cyskalyr::Vec3& outNormal) {
    float t = 0.0f;
    for (int iter = 0; iter <= kToiMaxIterations; ++iter) {
        const cyskalyr::RigidTransform tf{s.start.translation + s.disp * t, s.start.rotation};
        const GjkConvex a = GjkConvex::fromShapeCore(*s.castShape, tf);
        const float radii = a.radius + target.radius;
        const float reach = s.dispLen * (cyskalyr::max)(0.0f, maxT - t) + radii + kToiTolerance;
        const GjkResult g = gjkDistance(a, target, reach);
        if (g.beyondMaxDistance) {
            return false;
        }
        const bool lastIteration = (iter == kToiMaxIterations);
        if (g.intersecting) {
            // Initially overlapping (or numerically touching after advancement): penetration normal via EPA.
            ConvexDistanceResult dr{};
            cyskalyr::Vec3 n = s.disp * (1.0f / s.dispLen);
            cyskalyr::Vec3 pB = tf.translation;
            if (convexSignedDistance(a, target, -1.0f, dr)) {
                n = dr.normal;
                pB = dr.pointB;
            }
            outT = t;
            outPoint = pB;
            outNormal = -n;
            return true;
        }
        const float dist = g.coreDistance - radii;
        const float closing = cyskalyr::dot(s.disp, g.normal);
        if (dist <= kToiTolerance || lastIteration) {
            if (t <= 0.0f && dist > 0.0f && closing <= 0.0f) {
                return false; // touching but separating / sliding: nothing blocks this sweep
            }
            outT = t;
            outPoint = g.coreB - g.normal * target.radius;
            outNormal = -g.normal;
            return true;
        }
        if (closing <= 1e-9f * s.dispLen) {
            return false; // moving away or parallel: distance never decreases (convexity)
        }
        t += (dist - 0.5f * kToiTolerance) / closing;
        if (t > maxT) {
            return false;
        }
    }
    return false;
}

void offerHit(SweepState& s, float t, const cyskalyr::Vec3& p, const cyskalyr::Vec3& n, uint32_t sub, uint32_t child, uint16_t material) {
    if (!s.hit || t < s.bestT || (t == s.bestT && (child < s.childIndex || (child == s.childIndex && sub < s.subIndex)))) {
        s.hit = true;
        s.bestT = t;
        s.point = p;
        s.normal = n;
        s.subIndex = sub;
        s.childIndex = child;
        s.materialSlotId = material;
    }
}

// The box of the cast shape at the start of the sweep, in the frame of the target, and the way it goes there.
struct LocalSweep {
    cyskalyr::Aabb box;
    cyskalyr::Vec3 displacement;

    LocalSweep(const SweepState& s, const cyskalyr::RigidTransform& targetTf)
        : box(cyskalyr::inflated(
              cyskalyr::transformed(cyskalyr::relativeTo(s.start, targetTf), s.castShape->localBounds()), kToiTolerance)),
          displacement(cyskalyr::inverseRotate(targetTf.rotation, s.disp)) {}
};

void sweepAgainstTriangle(SweepState& s, const cyskalyr::RigidTransform& targetTf, const cyskalyr::Vec3& a,
                          const cyskalyr::Vec3& b, const cyskalyr::Vec3& c, uint32_t triIdx, uint32_t childIndex, uint16_t material) {
    const cyskalyr::Vec3 w[3] = {
        cyskalyr::transformPoint(targetTf, a),
        cyskalyr::transformPoint(targetTf, b),
        cyskalyr::transformPoint(targetTf, c),
    };
    float t = 0.0f;
    cyskalyr::Vec3 p{}, n{};
    if (advanceConvex(s, GjkConvex::fromPoints(w, 3), s.bestT, t, p, n)) {
        offerHit(s, t, p, n, triIdx, childIndex, material);
    }
}

void sweepAgainst(SweepState& s, const Shape& target, const cyskalyr::RigidTransform& targetTf, uint32_t childIndex) {
    if (target.isConvex()) {
        float t = 0.0f;
        cyskalyr::Vec3 p{}, n{};
        if (advanceConvex(s, GjkConvex::fromShapeCore(target, targetTf), s.bestT, t, p, n)) {
            offerHit(s, t, p, n, 0u, childIndex, 0);
        }
        return;
    }
    if (target.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(target);
        const LocalSweep local(s, targetTf);
        comp.castBoxLocal(local.box, local.displacement, s.bestT, [&](uint32_t i) {
            const auto& c = comp.children()[i];
            sweepAgainst(s, *c.shape, childPose(targetTf, c.localTransform), (childIndex == kNoChild) ? i : childIndex);
            return s.bestT;
        });
        return;
    }
    if (target.type() == ShapeType::TriangleMesh) {
        const auto& mesh = static_cast<const TriangleMeshShape&>(target);
        const LocalSweep local(s, targetTf);
        mesh.castBoxLocal(local.box, local.displacement, s.bestT, [&](uint32_t triIdx) {
            const auto& tri = mesh.triangles()[triIdx];
            sweepAgainstTriangle(s, targetTf, mesh.vertices()[tri.i0], mesh.vertices()[tri.i1], mesh.vertices()[tri.i2],
                                 triIdx, childIndex, tri.materialSlotId);
            return s.bestT;
        });
        return;
    }
    if (target.type() == ShapeType::HeightField) {
        const auto& hf = static_cast<const HeightFieldShape&>(target);
        const LocalSweep local(s, targetTf);
        hf.castBoxLocal(local.box, local.displacement, s.bestT,
                        [&](const cyskalyr::Vec3& a, const cyskalyr::Vec3& b, const cyskalyr::Vec3& c, uint32_t triIdx) {
                            sweepAgainstTriangle(s, targetTf, a, b, c, triIdx, childIndex, hf.triangleMaterial(triIdx));
                            return s.bestT;
                        });
    }
}

// Sweeps castShape (convex, or compound of convex children) against one target. Returns the best TOI found
// that is <= maxFraction.
bool sweepShapeLocal(
    const Shape& castShape,
    const cyskalyr::RigidTransform& startTf,
    const cyskalyr::Vec3& disp,
    const Shape& targetShape,
    const cyskalyr::RigidTransform& targetTf,
    float maxFraction,
    float& outFraction,
    cyskalyr::Vec3& outPoint,
    cyskalyr::Vec3& outNormal,
    uint32_t& outSubIndex,
    uint32_t& outChildIndex,
    uint16_t& outMaterial) {
    const float dispLen = cyskalyr::length(disp);
    if (dispLen <= 1e-10f) { // cm
        return false;
    }
    SweepState s{};
    s.disp = disp;
    s.dispLen = dispLen;
    s.bestT = maxFraction;

    if (castShape.type() == ShapeType::Compound) {
        const auto& comp = static_cast<const CompoundShape&>(castShape);
        for (const auto& c : comp.children()) {
            if (!c.shape || !c.shape->isConvex()) continue;
            s.castShape = c.shape.get();
            s.start = childPose(startTf, c.localTransform);
            sweepAgainst(s, targetShape, targetTf, kNoChild);
        }
    } else if (castShape.isConvex()) {
        s.castShape = &castShape;
        s.start = startTf;
        sweepAgainst(s, targetShape, targetTf, kNoChild);
    } else {
        return false; // non-convex cast shapes (meshes, heightfields) are not supported
    }

    if (!s.hit) {
        return false;
    }
    outFraction = s.bestT;
    outPoint = s.point;
    outNormal = cyskalyr::normalizeOr(s.normal, -disp * (1.0f / dispLen), 1e-6f);
    outSubIndex = s.subIndex;
    outChildIndex = s.childIndex;
    outMaterial = s.materialSlotId;
    return true;
}

} // namespace

void SceneQueries::upsertBody(const QueryBodyEntry& entry) {
    const BodyId id = entry.bodyId;
    if (id.index == kInvalidIndex) {
        return;
    }
    if (entries_.size() <= id.index) {
        entries_.resize(static_cast<size_t>(id.index) + 1);
    }
    QueryBodyEntry& e = entries_[id.index];
    if (e.bodyId != id) {
        if (e.bodyId.valid()) {
            // A stale generation of this slot (its removal was missed): drop it from the trees first.
            broadPhase_.remove(e.layer, e.bodyId);
        }
        e = entry;
    } else {
        e.transform = entry.transform;
        e.filter = entry.filter;
        e.layer = entry.layer;
        e.isTrigger = entry.isTrigger;
        // Only touch the shared_ptrs (atomic ref-count traffic) when the shapes actually changed.
        if (e.simpleShape.get() != entry.simpleShape.get()) e.simpleShape = entry.simpleShape;
        if (e.complexShape.get() != entry.complexShape.get()) e.complexShape = entry.complexShape;
        if (e.visibilityShape.get() != entry.visibilityShape.get()) e.visibilityShape = entry.visibilityShape;
    }
    broadPhase_.update(e.layer, e.bodyId, computeEntryWorldBounds(e));
}

SceneQueries::StagedTransform SceneQueries::stageBodyTransform(BodyId id, const cyskalyr::WorldRigidTransform& transform) {
    auto* const it = findEntry(id);
    if (it == nullptr) {
        return StagedTransform::UnknownBody;
    }
    it->transform = transform;
    return broadPhase_.needsUpdate(it->layer, id, computeEntryWorldBounds(*it))
        ? StagedTransform::NeedsTreeUpdate
        : StagedTransform::Done;
}

bool SceneQueries::updateBodyTransform(BodyId id, const cyskalyr::WorldRigidTransform& transform, bool enlargeOnly,
                                       const cyskalyr::DVec3& predictedDisplacement) {
    auto* const it = findEntry(id);
    if (it == nullptr) {
        return false;
    }
    it->transform = transform;
    broadPhase_.update(it->layer, id, computeEntryWorldBounds(*it), predictedDisplacement, enlargeOnly);
    return true;
}

void SceneQueries::queryAabb(
    BroadPhaseLayerMask layerMask,
    const cyskalyr::DAabb& box,
    FunctionRef<void(BodyId)> callback) const {
    std::shared_lock<std::shared_mutex> lock(mutex_);
    broadPhase_.queryAabb(layerMask, box, callback);
}

void SceneQueries::removeBody(BodyId id) {
    auto* const it = findEntry(id);
    if (it != nullptr) {
        broadPhase_.remove(it->layer, id);
        *it = QueryBodyEntry{};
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
    case QueryComplexity::Contact:
        return entry.simpleShape ? entry.simpleShape.get() : entry.complexShape.get();
    }
    return nullptr;
}

bool SceneQueries::raycast(
    const cyskalyr::DVec3& origin,
    const cyskalyr::Vec3& direction,
    float maxDistance,
    const QueryFilter& queryFilter,
    RaycastHit& outHit) const {
    CYI_SCOPE("Cyphys/Queries/raycast");
    const cyskalyr::Vec3 dirNorm = cyskalyr::normalizeOr(direction, cyskalyr::Vec3::zero(), 1e-6f);
    if (cyskalyr::lengthSquared(dirNorm) <= 1e-12f || maxDistance <= 0.0f) {
        return false;
    }
    std::shared_lock<std::shared_mutex> lock(mutex_);

    // One alpha adapter per call (captures by reference: fits std::function's small buffer, no allocation).
    BodyId currentId = BodyId::invalid();
    LocalAlphaTestFn localAlpha;
    if (queryFilter.alphaTest) {
        localAlpha = [&queryFilter, &currentId](uint32_t triIndex, uint16_t matSlot, float u, float v) {
            return queryFilter.alphaTest(currentId, triIndex, matSlot, u, v);
        };
    }

    bool hit = false;
    float bestT = maxDistance;
    RaycastHit best{};

    // Closest-first walk: each leaf is tested as soon as it is reached, and every node entering beyond the
    // best hit so far is skipped (no candidate list, no sort). Equal distances go to the lowest body id.
    broadPhase_.queryRayClosest(
        queryFilter.layerMask,
        origin,
        cyskalyr::DVec3(dirNorm),
        static_cast<double>(maxDistance),
        [&](BodyId id, double candTMin) -> double {
            if (candTMin > static_cast<double>(bestT) || isQueryIgnored(queryFilter, id)) {
                return static_cast<double>(bestT);
            }
            auto* const it = findEntry(id);
            if (it == nullptr) {
                return static_cast<double>(bestT);
            }
            const QueryBodyEntry& entry = *it;
            if (CollisionFilter::evaluatePair(queryFilter.filter, entry.filter) == CollisionResponse::Ignore) {
                return static_cast<double>(bestT);
            }
            const Shape* shape = selectShape(entry, queryFilter.complexity);
            if (!shape || (!queryFilter.includeTriggers && isTriggerTarget(entry, shape))) {
                return static_cast<double>(bestT);
            }

            const cyskalyr::Vec3 localO = cyskalyr::inverseTransformPoint(entry.transform, origin);
            const cyskalyr::Vec3 localD = cyskalyr::inverseRotate(entry.transform.rotation, dirNorm);
            currentId = id;

            LocalRayHit localHit{};
            if (shape->raycastLocal(localO, localD, bestT, localHit, queryFilter.simdBackend, localAlpha)) {
                if (!hit || localHit.t < bestT || (localHit.t == bestT && id < best.bodyId)) {
                    bestT = localHit.t;
                    best.bodyId = id;
                    best.distance = localHit.t;
                    best.position = origin + cyskalyr::DVec3(dirNorm) * static_cast<double>(localHit.t);
                    best.normal = cyskalyr::normalizeOr(cyskalyr::rotate(entry.transform.rotation, localHit.normal), cyskalyr::Vec3::unitZ(), 1e-6f);
                    best.subIndex = localHit.subIndex;
                    best.childIndex = localHit.childIndex;
                    best.materialSlotId = localHit.materialSlotId;
                    best.uvU = localHit.uvU;
                    best.uvV = localHit.uvV;
                    hit = true;
                }
            }
            return static_cast<double>(bestT);
        });

    if (hit) {
        outHit = best;
    }
    return hit;
}

void SceneQueries::raycastAll(
    const cyskalyr::DVec3& origin,
    const cyskalyr::Vec3& direction,
    float maxDistance,
    const QueryFilter& queryFilter,
    std::vector<RaycastHit>& outHits) const {
    CYI_SCOPE("Cyphys/Queries/raycastAll");
    outHits.clear();
    const cyskalyr::Vec3 dirNorm = cyskalyr::normalizeOr(direction, cyskalyr::Vec3::zero(), 1e-6f);
    if (cyskalyr::lengthSquared(dirNorm) <= 1e-12f || maxDistance <= 0.0f) {
        return;
    }
    std::shared_lock<std::shared_mutex> lock(mutex_);

    ScratchLease<BodyId> lease(tlsBodyCandidates);
    auto& candidates = lease.get();
    broadPhase_.queryRay(
        queryFilter.layerMask,
        origin,
        cyskalyr::DVec3(dirNorm),
        static_cast<double>(maxDistance),
        [&](BodyId id, double) {
            if (!isQueryIgnored(queryFilter, id)) {
                candidates.push_back(id);
            }
        });

    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

    BodyId currentId = BodyId::invalid();
    LocalAlphaTestFn localAlpha;
    if (queryFilter.alphaTest) {
        localAlpha = [&queryFilter, &currentId](uint32_t triIndex, uint16_t matSlot, float u, float v) {
            return queryFilter.alphaTest(currentId, triIndex, matSlot, u, v);
        };
    }

    for (BodyId id : candidates) {
        auto* const it = findEntry(id);
        if (it == nullptr) continue;
        const QueryBodyEntry& entry = *it;
        if (CollisionFilter::evaluatePair(queryFilter.filter, entry.filter) == CollisionResponse::Ignore) {
            continue;
        }
        const Shape* shape = selectShape(entry, queryFilter.complexity);
        if (!shape || (!queryFilter.includeTriggers && isTriggerTarget(entry, shape))) continue;

        const cyskalyr::Vec3 localO = cyskalyr::inverseTransformPoint(entry.transform, origin);
        const cyskalyr::Vec3 localD = cyskalyr::inverseRotate(entry.transform.rotation, dirNorm);
        currentId = id;
        LocalRayHit localHit{};
        if (shape->raycastLocal(localO, localD, maxDistance, localHit, queryFilter.simdBackend, localAlpha)) {
            RaycastHit h{};
            h.bodyId = id;
            h.distance = localHit.t;
            h.position = origin + cyskalyr::DVec3(dirNorm) * static_cast<double>(localHit.t);
            h.normal = cyskalyr::normalizeOr(cyskalyr::rotate(entry.transform.rotation, localHit.normal), cyskalyr::Vec3::unitZ(), 1e-6f);
            h.subIndex = localHit.subIndex;
            h.childIndex = localHit.childIndex;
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
    const cyskalyr::WorldRigidTransform& startTransform,
    const cyskalyr::Vec3& direction,
    float maxDistance,
    const QueryFilter& queryFilter,
    ShapeCastHit& outHit) const {
    CYI_SCOPE("Cyphys/Queries/shapeCast");
    const cyskalyr::Vec3 dirNorm = cyskalyr::normalizeOr(direction, cyskalyr::Vec3::zero(), 1e-6f);
    if (cyskalyr::lengthSquared(dirNorm) <= 1e-12f || maxDistance <= 0.0f) {
        return false;
    }
    std::shared_lock<std::shared_mutex> lock(mutex_);

    const cyskalyr::Vec3 disp = dirNorm * maxDistance;
    const cyskalyr::DAabb startBox = cyskalyr::inflated(
        cyskalyr::transformed(startTransform, castShape.localBounds()), static_cast<double>(kToiTolerance));
    const cyskalyr::DVec3 queryOrigin = startTransform.translation;
    const cyskalyr::RigidTransform localStart = cyskalyr::toCameraRelative(startTransform, queryOrigin);

    bool hit = false;
    float bestFrac = 1.0f;
    ShapeCastHit best{};

    // The bodies along the path, the nearest first, each one shortening what is left of it. Equal distances go to the
    // lowest body id: the order of the walk does not show in the result.
    const auto sweepBody = [&](BodyId id) {
        if (isQueryIgnored(queryFilter, id)) return;
        auto* const it = findEntry(id);
        if (it == nullptr) return;
        const QueryBodyEntry& entry = *it;
        // Only blocking geometry stops a sweep (Overlap responses are sensors for this purpose).
        if (CollisionFilter::evaluatePair(queryFilter.filter, entry.filter) != CollisionResponse::Block) {
            return;
        }
        const Shape* targetShape = selectShape(entry, queryFilter.complexity);
        if (!targetShape || (!queryFilter.includeTriggers && isTriggerTarget(entry, targetShape))) return;

        const cyskalyr::RigidTransform localTarget = cyskalyr::toCameraRelative(entry.transform, queryOrigin);
        float frac = 1.0f;
        cyskalyr::Vec3 pt = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 norm = cyskalyr::Vec3::unitZ();
        uint32_t sub = 0;
        uint32_t child = kNoChild;
        uint16_t material = 0;
        if (sweepShapeLocal(castShape, localStart, disp, *targetShape, localTarget, bestFrac, frac, pt, norm, sub, child, material)) {
            if (!hit || frac < bestFrac || (frac == bestFrac && id < best.bodyId)) {
                bestFrac = frac;
                best.bodyId = id;
                best.fraction = frac;
                best.position = cyskalyr::toWorld(pt, queryOrigin);
                best.normal = norm;
                best.subIndex = sub;
                best.childIndex = child;
                best.materialSlotId = material;
                hit = true;
            }
        }
    };
    broadPhase_.queryBoxCastClosest(
        queryFilter.layerMask, startBox, cyskalyr::DVec3(disp), 1.0, [&](BodyId id, double entry) -> double {
            if (entry <= static_cast<double>(bestFrac)) {
                sweepBody(id);
            }
            return static_cast<double>(bestFrac);
        });

    if (hit) {
        outHit = best;
    }
    return hit;
}

void SceneQueries::overlap(
    const Shape& queryShape,
    const cyskalyr::WorldRigidTransform& transform,
    const QueryFilter& queryFilter,
    std::vector<OverlapHit>& outHits) const {
    CYI_SCOPE("Cyphys/Queries/overlap");
    outHits.clear();
    std::shared_lock<std::shared_mutex> lock(mutex_);
    const cyskalyr::DAabb queryBox = cyskalyr::transformed(transform, queryShape.localBounds());

    ScratchLease<BodyId> lease(tlsBodyCandidates);
    auto& candidates = lease.get();
    broadPhase_.queryAabb(queryFilter.layerMask, queryBox, [&](BodyId id) {
        if (!isQueryIgnored(queryFilter, id)) {
            candidates.push_back(id);
        }
    });
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

    const cyskalyr::DVec3 queryOrigin = transform.translation;
    const cyskalyr::RigidTransform localQ = cyskalyr::toCameraRelative(transform, queryOrigin);

    for (BodyId id : candidates) {
        auto* const it = findEntry(id);
        if (it == nullptr) continue;
        const QueryBodyEntry& entry = *it;
        if (CollisionFilter::evaluatePair(queryFilter.filter, entry.filter) == CollisionResponse::Ignore) {
            continue;
        }
        const Shape* targetShape = selectShape(entry, queryFilter.complexity);
        if (!targetShape) continue;

        uint32_t sub = 0;
        uint32_t child = kNoChild;
        if (shapeOverlapLocal(queryShape, localQ, *targetShape, cyskalyr::toCameraRelative(entry.transform, queryOrigin), sub, child)) {
            outHits.push_back(OverlapHit{id, sub, child});
        }
    }
}

} // namespace cyphys
