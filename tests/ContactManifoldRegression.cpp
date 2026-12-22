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

} // namespace

int main() {
    capsulesSideBySide();
    if (gFailures != 0) {
        std::cerr << gFailures << " failure(s) in cyphys_contact_manifold_regression\n";
        return 1;
    }
    std::cout << "[PASS] cyphys_contact_manifold_regression\n";
    return 0;
}
