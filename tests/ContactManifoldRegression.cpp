// The contacts collideShapes returns, against what the geometry says: each point must tell a true distance, and the
// points of a manifold must be where the shapes meet. Random but reproducible placements.

#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/collision/Primitives.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <vector>

namespace {

using cyskalyr::Quat;
using cyskalyr::Vec3;

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] ContactManifoldRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

/// std::uniform_real_distribution is not the same on every standard library; this is.
class Random {
public:
    explicit Random(uint32_t seed) : engine_(seed) {}
    float between(float lo, float hi) {
        return lo + (hi - lo) * (static_cast<float>(engine_()) * (1.0f / 4294967296.0f));
    }
    Vec3 direction() {
        for (;;) {
            const Vec3 v{between(-1, 1), between(-1, 1), between(-1, 1)};
            const float len = cyskalyr::length(v);
            if (len > 0.1f && len < 1.0f) return v * (1.0f / len);
        }
    }

private:
    std::mt19937 engine_;
};

/// Distance between two segments, by a search that does not care whether they are parallel (convex in each
/// parameter: alternate projections, from both ends, are exact to a small fraction of a millimetre here).
double segmentDistance(const Vec3& a0, const Vec3& a1, const Vec3& b0, const Vec3& b1) {
    const cyskalyr::DVec3 p(a0), d(a1 - a0), q(b0), e(b1 - b0);
    double best = 1e30;
    for (int i = 0; i <= 2000; ++i) {
        const cyskalyr::DVec3 onA = p + d * (static_cast<double>(i) / 2000.0);
        const double t = cyskalyr::clamp(cyskalyr::dot(onA - q, e) / cyskalyr::dot(e, e), 0.0, 1.0);
        best = (std::min)(best, cyskalyr::length(onA - (q + e * t)));
    }
    return best;
}

/// B4: capsules side by side have a point at each end of the stretch where they touch; across each other, one point.
void capsulesSideBySide() {
    const Quat lying = Quat::fromAxisAngle(Vec3::unitY(), 0.5f * cyskalyr::kPi); // along X
    {
        const cyphys::CapsuleShape a(30.0f, 100.0f);
        const cyphys::CapsuleShape b(20.0f, 60.0f);
        std::vector<cyphys::ContactManifold> manifolds;
        cyphys::collideShapes(a, {{0, 0, 0}, lying}, b, {{70, 0, 49.9f}, lying}, 2.0f, manifolds);
        CHECK(manifolds.size() == 1);
        if (manifolds.size() == 1) {
            const cyphys::ContactManifold& m = manifolds[0];
            CHECK(m.pointCount == 2);
            CHECK(m.normal.z > 0.9999f);
            // The axes face each other from x = 10 to x = 100.
            const float x0 = m.points[0].worldPointA.x;
            const float x1 = m.points[1].worldPointA.x;
            CHECK(std::fabs((std::min)(x0, x1) - 10.0f) < 0.01f);
            CHECK(std::fabs((std::max)(x0, x1) - 100.0f) < 0.01f);
            CHECK(m.points[0].featureId != m.points[1].featureId);
            CHECK(std::fabs(m.points[0].separation + 0.1f) < 1e-3f);
            CHECK(std::fabs(m.points[1].separation + 0.1f) < 1e-3f);
        }
        manifolds.clear();
        const Quat across = Quat::fromAxisAngle(Vec3::unitZ(), 1.2f) * lying;
        cyphys::collideShapes(a, {{0, 0, 0}, lying}, b, {{0, 0, 49.9f}, across}, 2.0f, manifolds);
        CHECK(manifolds.size() == 1 && manifolds[0].pointCount == 1);
        manifolds.clear();
        // End to end: nothing faces, one point.
        cyphys::collideShapes(a, {{0, 0, 0}, lying}, b, {{209.5f, 0, 0}, lying}, 2.0f, manifolds);
        CHECK(manifolds.size() == 1 && manifolds[0].pointCount == 1);
    }

    Random random(4);
    int pairs = 0;
    int lines = 0;
    for (int i = 0; i < 6000; ++i) {
        const cyphys::CapsuleShape a(random.between(1, 40), random.between(1, 150));
        const cyphys::CapsuleShape b(random.between(1, 40), random.between(1, 150));
        const Vec3 axis = random.direction();
        const Quat qA = cyskalyr::Quat::fromTo(Vec3::unitZ(), axis);
        // From exactly parallel to about 30 degrees, small angles as often as large ones.
        const float angle = i % 8 == 0 ? 0.0f : std::pow(10.0f, random.between(-4.0f, -0.3f));
        const Quat qB = Quat::fromAxisAngle(random.direction(), angle) * qA;
        Vec3 side = random.direction();
        side = cyskalyr::normalize(side - axis * cyskalyr::dot(side, axis));
        const float reach = a.halfHeight() + b.halfHeight();
        const Vec3 offset = side * (a.radius() + b.radius() + random.between(-1.0f, 2.0f)) + axis * random.between(-reach, reach);
        const cyskalyr::RigidTransform tfA{{100, -50, 20}, qA};
        const cyskalyr::RigidTransform tfB{tfA.translation + offset, qB};
        std::vector<cyphys::ContactManifold> manifolds;
        cyphys::collideShapes(a, tfA, b, tfB, 2.0f, manifolds);

        const Vec3 halfA = cyskalyr::transformDirection(tfA, {0, 0, a.halfHeight()});
        const Vec3 halfB = cyskalyr::transformDirection(tfB, {0, 0, b.halfHeight()});
        const double gap = segmentDistance(tfA.translation - halfA, tfA.translation + halfA,
                                           tfB.translation - halfB, tfB.translation + halfB) - a.radius() - b.radius();
        if (gap > 1.9) {
            continue;
        }
        ++pairs;
        CHECK(manifolds.size() == 1);
        if (manifolds.size() != 1) continue;
        const cyphys::ContactManifold& m = manifolds[0];
        CHECK(cyskalyr::dot(m.normal, offset) > 0.0f);
        float nearest = 1e30f;
        for (uint8_t p = 0; p < m.pointCount; ++p) {
            const cyphys::ContactPoint& cp = m.points[p];
            nearest = (std::min)(nearest, cp.separation);
            // What the point says is what its two ends measure along the normal.
            CHECK(std::fabs(cyskalyr::dot(cp.worldPointB - cp.worldPointA, m.normal) - cp.separation) < 2e-3f);
        }
        CHECK(std::fabs(static_cast<double>(nearest) - gap) < 0.02);
        lines += m.pointCount == 2 ? 1 : 0;
    }
    CHECK(pairs > 2000);
    CHECK(lines > pairs / 3);
}

/// How far a point is outside of a box, a cylinder or a capsule (negative inside).
float outside(const cyphys::Shape& shape, const cyskalyr::RigidTransform& tf, const Vec3& worldPoint) {
    const Vec3 p = cyskalyr::inverseTransformPoint(tf, worldPoint);
    switch (shape.type()) {
    case cyphys::ShapeType::Box: {
        const Vec3 h = static_cast<const cyphys::BoxShape&>(shape).halfExtents();
        return (std::max)({std::fabs(p.x) - h.x, std::fabs(p.y) - h.y, std::fabs(p.z) - h.z});
    }
    case cyphys::ShapeType::Cylinder: {
        const auto& c = static_cast<const cyphys::CylinderShape&>(shape);
        return (std::max)(std::hypot(p.x, p.y) - c.radius(), std::fabs(p.z) - c.halfHeight());
    }
    default: {
        const auto& c = static_cast<const cyphys::CapsuleShape&>(shape);
        const float z = std::fabs(p.z) - c.halfHeight();
        return cyskalyr::length(Vec3{p.x, p.y, (std::max)(z, 0.0f)}) - c.radius();
    }
    }
}

/// B3: every contact of a cylinder is on both shapes. Points past the edge of the other shape used to hold drums in
/// the air, and changed from one step to the next.
void cylinderContactsOnBothShapes() {
    Random random(3);
    int touching = 0;
    int flat = 0;
    for (int i = 0; i < 20000; ++i) {
        const cyphys::CylinderShape cylinder(random.between(5, 60), random.between(5, 60));
        const cyphys::BoxShape box({random.between(5, 60), random.between(5, 60), random.between(5, 60)});
        const cyphys::CylinderShape round(random.between(5, 60), random.between(5, 60));
        const cyphys::CapsuleShape capsule(random.between(5, 60), random.between(5, 60));
        const cyphys::Shape* const others[] = {&box, &round, &capsule};
        const cyphys::Shape& other = *others[i % 3];

        // One on the other along an axis of each, turned by nothing, little or anything.
        const Quat quarter[] = {Quat::identity(), Quat::fromAxisAngle(Vec3::unitX(), 0.5f * cyskalyr::kPi), Quat::fromAxisAngle(Vec3::unitY(), 0.5f * cyskalyr::kPi)};
        const float spin = random.between(-3.0f, 3.0f);
        const float tilt = i % 4 == 0 ? 0.0f : std::pow(10.0f, random.between(-4.0f, 0.2f));
        const Quat turn = Quat::fromAxisAngle(random.direction(), tilt) * Quat::fromAxisAngle(Vec3::unitZ(), spin);
        const cyskalyr::RigidTransform tfA{{30, 10, 200}, cyskalyr::normalize(turn * quarter[(i / 12) % 3])};
        cyskalyr::RigidTransform tfB{{30 + random.between(-60, 60), 10 + random.between(-60, 60), 0}, quarter[(i / 36) % 3]};
        const float bottom = cyskalyr::transformPoint(tfA, cylinder.support(cyskalyr::inverseTransformDirection(tfA, {0, 0, -1}))).z;
        const float top = cyskalyr::transformPoint(tfB, other.support(cyskalyr::inverseTransformDirection(tfB, {0, 0, 1}))).z;
        tfB.translation.z = bottom - top - random.between(-1.0f, 1.0f);

        for (const bool swapped : {false, true}) {
            std::vector<cyphys::ContactManifold> manifolds;
            if (swapped) {
                cyphys::collideShapes(other, tfB, cylinder, tfA, 2.0f, manifolds);
            } else {
                cyphys::collideShapes(cylinder, tfA, other, tfB, 2.0f, manifolds);
            }
            if (manifolds.empty()) continue;
            const cyphys::ContactManifold& m = manifolds[0];
            ++touching;
            flat += m.pointCount >= 3 ? 1 : 0;
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                const cyphys::ContactPoint& cp = m.points[p];
                const Vec3& onCylinder = swapped ? cp.worldPointB : cp.worldPointA;
                const Vec3& onOther = swapped ? cp.worldPointA : cp.worldPointB;
                CHECK(outside(cylinder, tfA, onCylinder) < 0.1f);
                CHECK(outside(other, tfB, onOther) < 0.1f);
                CHECK(std::fabs(cyskalyr::dot(cp.worldPointB - cp.worldPointA, m.normal) - cp.separation) < 0.02f);
            }
        }
    }
    CHECK(touching > 10000);
    CHECK(flat > touching / 10);
}

/// B3: what lays flat has the points of its outline that are above the other shape, whichever comes first.
void cylinderPatches() {
    const Quat lying = Quat::fromAxisAngle(Vec3::unitY(), 0.5f * cyskalyr::kPi); // along X
    const cyphys::CylinderShape drum(30.0f, 45.0f);
    const cyphys::BoxShape slab({100.0f, 100.0f, 10.0f});
    const cyphys::CylinderShape disc(100.0f, 10.0f);
    const cyphys::CapsuleShape log(20.0f, 40.0f);
    const auto extent = [](const cyphys::ContactManifold& m) {
        cyskalyr::Aabb box = cyskalyr::Aabb::fromCenterExtents(m.points[0].worldPointA, Vec3::zero());
        for (uint8_t p = 1; p < m.pointCount; ++p) {
            box.lower = cyskalyr::min(box.lower, m.points[p].worldPointA);
            box.upper = cyskalyr::max(box.upper, m.points[p].worldPointA);
        }
        return box;
    };
    struct Case {
        const cyphys::Shape& top;
        cyskalyr::RigidTransform tfTop;
        const cyphys::Shape& under;
        cyskalyr::RigidTransform tfUnder;
        int points;
        Vec3 lower, upper; ///< what the points must span, within the sides of the polygon
        float tolerance;
    };
    const Case cases[] = {
        {drum, {{0, 0, 54.99f}, Quat::identity()}, slab, {{0, 0, 0}, Quat::identity()}, 4, {-30, -30, 0}, {30, 30, 0}, 9.0f},
        {drum, {{0, 0, 54.99f}, Quat::identity()}, disc, {{0, 0, 0}, Quat::identity()}, 4, {-30, -30, 0}, {30, 30, 0}, 9.0f},
        // Past the edge: only the part over the slab.
        {drum, {{110, 0, 54.99f}, Quat::identity()}, slab, {{0, 0, 0}, Quat::identity()}, 4, {80, -28.3f, 0}, {100, 28.3f, 0}, 9.0f},
        {drum, {{0, 0, 39.99f}, lying}, slab, {{0, 0, 0}, Quat::identity()}, 2, {-45, 0, 0}, {45, 0, 0}, 0.1f},
        {drum, {{80, 0, 39.99f}, lying}, slab, {{0, 0, 0}, Quat::identity()}, 2, {35, 0, 0}, {100, 0, 0}, 0.1f},
        {drum, {{0, 0, 39.99f}, lying}, disc, {{0, 0, 0}, Quat::identity()}, 2, {-45, 0, 0}, {45, 0, 0}, 0.1f},
        {drum, {{60, 0, 59.99f}, lying}, drum, {{0, 0, 0}, lying}, 2, {15, 0, 0}, {45, 0, 0}, 0.1f},
        {drum, {{60, 0, 49.99f}, lying}, log, {{0, 0, 0}, lying}, 2, {15, 0, 0}, {40, 0, 0}, 0.1f},
        {log, {{0, 0, 64.99f}, lying}, drum, {{0, 0, 0}, Quat::identity()}, 2, {-30, 0, 0}, {30, 0, 0}, 0.7f},
    };
    for (const Case& c : cases) {
        for (const bool swapped : {false, true}) {
            std::vector<cyphys::ContactManifold> manifolds;
            if (swapped) {
                cyphys::collideShapes(c.under, c.tfUnder, c.top, c.tfTop, 2.0f, manifolds);
            } else {
                cyphys::collideShapes(c.top, c.tfTop, c.under, c.tfUnder, 2.0f, manifolds);
            }
            CHECK(manifolds.size() == 1);
            if (manifolds.size() != 1) continue;
            const cyphys::ContactManifold& m = manifolds[0];
            CHECK(m.pointCount == c.points);
            CHECK(std::fabs(m.normal.z) > 0.99999f);
            const cyskalyr::Aabb box = extent(m);
            CHECK(std::fabs(box.lower.x - c.lower.x) < c.tolerance && std::fabs(box.upper.x - c.upper.x) < c.tolerance);
            CHECK(std::fabs(box.lower.y - c.lower.y) < c.tolerance && std::fabs(box.upper.y - c.upper.y) < c.tolerance);
        }
    }
}

} // namespace

int main() {
    capsulesSideBySide();
    cylinderContactsOnBothShapes();
    cylinderPatches();
    if (gFailures != 0) {
        std::cerr << gFailures << " failure(s) in cyphys_contact_manifold_regression\n";
        return 1;
    }
    std::cout << "[PASS] cyphys_contact_manifold_regression\n";
    return 0;
}
