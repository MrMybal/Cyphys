#include "cyphys/collision/CompoundShape.h"

#include <utility>
#include "math/DeterminismMath.h"

namespace cyphys {

CompoundShape::CompoundShape(std::vector<SubShape> children)
    : children_(std::move(children)) {
    flags_ = ShapeFlag_SimpleCollision;
    bounds_ = cyskalyr::Aabb::empty();
    childBounds_.reserve(children_.size());
    for (const auto& c : children_) {
        cyskalyr::Aabb cb = cyskalyr::Aabb::empty(); // empty (never overlaps) for null children
        if (c.shape) {
            cb = cyskalyr::transformed(c.localTransform, c.shape->localBounds());
            bounds_.expand(cb);
        }
        childBounds_.push_back(cb);
    }
    if (bounds_.isEmpty()) {
        bounds_ = cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {1.0f, 1.0f, 1.0f});
    }
}

MassProperties CompoundShape::computeMassProperties(float density) const noexcept {
    float totalMass = 0.0f;
    float totalVol = 0.0f;
    cyskalyr::Vec3 weightedCom = cyskalyr::Vec3::zero();

    for (const auto& c : children_) {
        if (!c.shape) {
            continue;
        }
        const MassProperties mp = c.shape->computeMassProperties(density);
        const cyskalyr::Vec3 childCom = cyskalyr::transformPoint(c.localTransform, mp.centerOfMass);
        totalMass += mp.mass;
        totalVol += mp.volume;
        weightedCom += childCom * mp.mass;
    }

    if (totalMass <= math::kSmallEpsilon) {
        return MassProperties{};
    }

    const cyskalyr::Vec3 com = weightedCom / totalMass;
    cyskalyr::Mat3 totalInertia = cyskalyr::Mat3::zero();

    for (const auto& c : children_) {
        if (!c.shape) {
            continue;
        }
        const MassProperties mp = c.shape->computeMassProperties(density);
        const cyskalyr::Mat3 rot = cyskalyr::Mat3::fromQuat(c.localTransform.rotation);
        const cyskalyr::Mat3 rotI = rot * mp.inertia.matrix * cyskalyr::transpose(rot);
        const cyskalyr::Vec3 r = cyskalyr::transformPoint(c.localTransform, mp.centerOfMass) - com;
        const float rSq = cyskalyr::lengthSquared(r);
        // Parallel axis theorem: I_total += R*I*R^T + m * (|r|^2 * E - r * r^T)
        const cyskalyr::Mat3 outer{
            {r.x * r.x, r.y * r.x, r.z * r.x},
            {r.x * r.y, r.y * r.y, r.z * r.y},
            {r.x * r.z, r.y * r.z, r.z * r.z},
        };
        const cyskalyr::Mat3 shift = (cyskalyr::Mat3::fromScale({rSq, rSq, rSq}) - outer) * mp.mass;
        totalInertia = totalInertia + rotI + shift;
    }

    return MassProperties{totalMass, totalVol, com, InertiaTensor{totalInertia}};
}

bool CompoundShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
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
        const cyskalyr::Vec3 localO = cyskalyr::inverseTransformPoint(c.localTransform, origin);
        const cyskalyr::Vec3 localD = cyskalyr::inverseTransformDirection(c.localTransform, dir);
        LocalRayHit childHit{};
        if (c.shape->raycastLocal(localO, localD, bestT, childHit, simdBackend, alphaTest)) {
            if (childHit.t <= bestT) {
                bestT = childHit.t;
                bestHit = childHit;
                bestHit.normal = cyskalyr::normalizeOr(cyskalyr::transformDirection(c.localTransform, childHit.normal), cyskalyr::Vec3::unitZ(), 1e-6f);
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
