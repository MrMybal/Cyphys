#include "cyphys/collision/CompoundShape.h"

#include <utility>

namespace cyphys {

CompoundShape::CompoundShape(std::vector<SubShape> children)
    : children_(std::move(children)) {
    flags_ = ShapeFlag_SimpleCollision;
    bounds_ = Aabb3f::empty();
    childBounds_.reserve(children_.size());
    for (const auto& c : children_) {
        Aabb3f cb = Aabb3f::empty(); // empty (never overlaps) for null children
        if (c.shape) {
            cb = c.shape->localBounds().transformed(c.localTransform);
            bounds_.expand(cb);
        }
        childBounds_.push_back(cb);
    }
    if (!bounds_.isValid()) {
        bounds_ = Aabb3f::fromCenterExtents(Vec3::zero(), {0.01f, 0.01f, 0.01f});
    }
}

MassProperties CompoundShape::computeMassProperties(float density) const noexcept {
    float totalMass = 0.0f;
    float totalVol = 0.0f;
    Vec3 weightedCom = Vec3::zero();

    for (const auto& c : children_) {
        if (!c.shape) {
            continue;
        }
        const MassProperties mp = c.shape->computeMassProperties(density);
        const Vec3 childCom = c.localTransform.transformPoint(mp.centerOfMass);
        totalMass += mp.mass;
        totalVol += mp.volume;
        weightedCom += childCom * mp.mass;
    }

    if (totalMass <= math::kSmallEpsilon) {
        return MassProperties{};
    }

    const Vec3 com = weightedCom / totalMass;
    Mat3 totalInertia = Mat3::zero();

    for (const auto& c : children_) {
        if (!c.shape) {
            continue;
        }
        const MassProperties mp = c.shape->computeMassProperties(density);
        const Mat3 rot = c.localTransform.rotation.toMat3();
        const Mat3 rotI = rot * mp.inertia.matrix * rot.transposed();
        const Vec3 r = c.localTransform.transformPoint(mp.centerOfMass) - com;
        const float rSq = r.lengthSq();
        // Parallel axis theorem: I_total += R*I*R^T + m * (|r|^2 * E - r * r^T)
        const Mat3 outer{
            {r.x * r.x, r.y * r.x, r.z * r.x},
            {r.x * r.y, r.y * r.y, r.z * r.y},
            {r.x * r.z, r.y * r.z, r.z * r.z},
        };
        const Mat3 shift = (Mat3::diagonal({rSq, rSq, rSq}) - outer) * mp.mass;
        totalInertia = totalInertia + rotI + shift;
    }

    return MassProperties{totalMass, totalVol, com, InertiaTensor{totalInertia}};
}

bool CompoundShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend simdBackend,
    const LocalAlphaTestFn& alphaTest) const {
    bool hit = false;
    float bestT = maxT;
    LocalRayHit bestHit{};

    for (size_t i = 0; i < children_.size(); ++i) {
        const auto& c = children_[i];
        if (!c.shape) {
            continue;
        }
        const Vec3 localO = c.localTransform.inverseTransformPoint(origin);
        const Vec3 localD = c.localTransform.inverseTransformDir(dir);
        LocalRayHit childHit{};
        if (c.shape->raycastLocal(localO, localD, bestT, childHit, simdBackend, alphaTest)) {
            if (childHit.t <= bestT) {
                bestT = childHit.t;
                bestHit = childHit;
                bestHit.normal = c.localTransform.transformDir(childHit.normal).normalized(Vec3::unitY());
                // Keep the leaf feature (triangle index / hull face) and its material slot from the child;
                // the child index is reported separately (outermost compound wins for nested compounds).
                bestHit.subIndex = childHit.subIndex;
                bestHit.childIndex = static_cast<uint32_t>(i);
                hit = true;
            }
        }
    }

    if (hit) {
        outHit = bestHit;
    }
    return hit;
}

} // namespace cyphys
