#pragma once

#include "cyphys/collision/Shape.h"
#include "cyphys/core/Types.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <array>
#include <cstdint>
#include <vector>

namespace cyphys {

struct ContactPoint {
    cyskalyr::Vec3 localPointA = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 localPointB = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 worldPointA = cyskalyr::Vec3::zero(); // island-local space
    cyskalyr::Vec3 worldPointB = cyskalyr::Vec3::zero(); // island-local space
    float separation = 0.0f;         // negative = penetration, positive = speculative gap
    uint32_t featureId = 0;
    float normalImpulse = 0.0f;
    float tangentImpulse1 = 0.0f;
    float tangentImpulse2 = 0.0f;
    /// Normal relative velocity (vB - vA)·n sampled before the solve (negative = approaching). Written by the solver.
    float relativeVelocity = 0.0f;
    /// Largest accumulated normal impulse seen during the step (restitution gate). Written by the solver.
    float maxNormalImpulse = 0.0f;
    /// Total normal impulse (N·s) delivered over all substeps of the step. Written by the solver.
    float totalNormalImpulse = 0.0f;
};

struct ContactManifold {
    static constexpr uint8_t kMaxPoints = 4;

    BodyId bodyA = BodyId::invalid();
    BodyId bodyB = BodyId::invalid();
    uint32_t indexA = kInvalidIndex;
    uint32_t indexB = kInvalidIndex;
    /// Contact normal pointing from body A toward body B.
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    std::array<ContactPoint, kMaxPoints> points{};
    uint8_t pointCount = 0;
    float friction = 0.5f;
    float restitution = 0.0f;
    float restitutionThreshold = 100.0f; // cm/s
    bool isTrigger = false;

    void addPoint(const ContactPoint& pt) noexcept;
};

/// Generates contact manifold(s) between shapeA and shapeB in island-local coordinates.
/// Supports analytical primitives (box against capsule included), separating axes with face clipping for two
/// boxes, two convex hulls and a box or a hull against a triangle, GJK+EPA for the other convex pairs,
/// CompoundShape, HeightFieldShape, and TriangleMeshShape with anti-ghost active-edge filtering.
void collideShapes(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float speculativeDistance,
    std::vector<ContactManifold>& outManifolds);

/// Same as above, with a separating-axis cache for the pair: one word the caller keeps between steps (0 for a
/// new pair). When the axis that separated two boxes last time, or the direction that separated two other convex
/// shapes, still separates them by more than the speculative distance, the pair is rejected without the full
/// test; the result is the same as without it.
void collideShapes(
    const Shape& shapeA,
    const cyskalyr::RigidTransform& tfA,
    const Shape& shapeB,
    const cyskalyr::RigidTransform& tfB,
    float speculativeDistance,
    std::vector<ContactManifold>& outManifolds,
    uint32_t& separatingAxisCache);

} // namespace cyphys
