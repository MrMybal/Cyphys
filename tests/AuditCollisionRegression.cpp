// Regression tests for the Collision fixes from the 2026-11 code audit.
#include "cyphys/Cyphys.h"
#include "cyphys/collision/Gjk.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <limits>
#include <set>
#include <thread>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] AuditCollisionRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

using namespace cyphys;

// Flat n x n grid of quads in the XY plane at height z (cm), triangles facing +Z.
cook::MeshInput makeFlatGrid(int n, float spacing, float z, float origin) {
    cook::MeshInput in;
    for (int x = 0; x <= n; ++x) {
        for (int y = 0; y <= n; ++y) {
            in.vertices.push_back({origin + static_cast<float>(x) * spacing, origin + static_cast<float>(y) * spacing, z});
        }
    }
    for (int x = 0; x < n; ++x) {
        for (int y = 0; y < n; ++y) {
            const uint32_t i00 = static_cast<uint32_t>(x * (n + 1) + y);
            const uint32_t i01 = i00 + 1;                            // next along Y
            const uint32_t i10 = i00 + static_cast<uint32_t>(n + 1); // next along X
            const uint32_t i11 = i10 + 1;
            in.indices.insert(in.indices.end(), {i00, i10, i01, i01, i10, i11});
        }
    }
    return in;
}

std::shared_ptr<ConvexHullShape> makeHullBox(float hx, float hy, float hz) {
    std::vector<cyskalyr::Vec3> pts;
    for (int sx : {-1, 1})
        for (int sy : {-1, 1})
            for (int sz : {-1, 1})
                pts.push_back({static_cast<float>(sx) * hx, static_cast<float>(sy) * hy, static_cast<float>(sz) * hz});
    return cook::cookConvexHull(pts).value;
}

PhysicsWorldConfig singleThreadConfig() {
    PhysicsWorldConfig cfg;
    cfg.workerThreads = 1;
    return cfg;
}

// Drops `shape` onto `ground` (static) and simulates `frames` steps. Returns final pose and max |v| of the
// last 30 frames.
struct DropResult {
    cyskalyr::WorldRigidTransform pose;
    float lateSpeed = 0.0f;
    bool finite = true;
};

DropResult dropOnto(std::shared_ptr<const Shape> ground, const cyskalyr::WorldRigidTransform& groundTf,
                    std::shared_ptr<const Shape> shape, const cyskalyr::WorldRigidTransform& start, int frames) {
    PhysicsWorld world(singleThreadConfig());
    BodyDesc g;
    g.motionType = MotionType::Static;
    g.shape = std::move(ground);
    g.transform = groundTf;
    (void)world.createBody(g);
    BodyDesc d;
    d.motionType = MotionType::Dynamic;
    d.shape = std::move(shape);
    d.transform = start;
    d.allowSleep = false;
    const BodyId id = world.createBody(d);
    DropResult r{};
    for (int f = 0; f < frames; ++f) {
        world.step(1.0f / 60.0f);
        if (f >= frames - 30) {
            r.lateSpeed = (cyskalyr::max)(r.lateSpeed, cyskalyr::length(world.getBodyLinearVelocity(id)));
        }
    }
    r.pose = world.getBodyTransform(id);
    r.finite = cyskalyr::isFinite(r.pose.translation) && cyskalyr::isFinite(r.pose.rotation);
    return r;
}

// --------------------------------------------------------------------------------------------------------
// 1. Box / hull resting on a triangle mesh and on a heightfield (was an access violation: the internal
//    triangle proxy reported ShapeType::ConvexHull and got static_cast to ConvexHullShape).
// --------------------------------------------------------------------------------------------------------
void testRestingOnMeshAndHeightfield() {
    auto mesh = cook::cookTriangleMesh(makeFlatGrid(8, 100.0f, 0.0f, -400.0f)).value;
    std::vector<float> samples(9 * 9, 25.0f);
    auto hf = std::make_shared<HeightFieldShape>(9, 9, 100.0f, 100.0f, samples);
    auto box = std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    auto hull = makeHullBox(40.0f, 40.0f, 30.0f);

    const cyskalyr::WorldRigidTransform meshTf = cyskalyr::WorldRigidTransform::identity();
    const cyskalyr::WorldRigidTransform hfTf{{-400.0, -400.0, 0.0}, cyskalyr::Quat::identity()};

    {
        const auto r = dropOnto(mesh, meshTf, box, {{20.0, 30.0, 150.0}, cyskalyr::Quat::identity()}, 120);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.translation.z - 50.0) < 3.0);
        CHECK(r.lateSpeed < 5.0f);
    }
    {
        const auto r = dropOnto(mesh, meshTf, hull, {{70.0, -60.0, 150.0}, cyskalyr::Quat::identity()}, 120);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.translation.z - 30.0) < 3.0);
        CHECK(r.lateSpeed < 5.0f);
    }
    {
        const auto r = dropOnto(hf, hfTf, box, {{20.0, 30.0, 150.0}, cyskalyr::Quat::identity()}, 120);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.translation.z - 75.0) < 3.0);
        CHECK(r.lateSpeed < 5.0f);
    }
    {
        const auto r = dropOnto(hf, hfTf, hull, {{70.0, -60.0, 150.0}, cyskalyr::Quat::identity()}, 120);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.translation.z - 55.0) < 3.0);
        CHECK(r.lateSpeed < 5.0f);
    }
    {
        // Rotated box landing on an edge, cylinder and capsule (general GJK/EPA + capsule-triangle paths).
        const cyskalyr::Quat tilted = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitX(), 0.2f) * cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitZ(), 0.3f)
            * cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitY(), 0.5f);
        const auto r = dropOnto(mesh, meshTf, box, {{-30.0, 10.0, 200.0}, tilted}, 180);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.translation.z - 50.0) < 3.0);
        const auto rc = dropOnto(mesh, meshTf, std::make_shared<CylinderShape>(30.0f, 40.0f),
                                 {{10.0, 20.0, 150.0}, cyskalyr::Quat::identity()}, 120);
        CHECK(rc.finite);
        CHECK(std::fabs(rc.pose.translation.z - 40.0) < 3.0);
        const auto rk = dropOnto(hf, hfTf, std::make_shared<CapsuleShape>(20.0f, 40.0f),
                                 {{10.0, 20.0, 150.0}, cyskalyr::Quat::fromAxisAngle({1.0f, 0.0f, 0.0f}, 1.5707963f)}, 150);
        CHECK(rk.finite);
        CHECK(std::fabs(rk.pose.translation.z - 45.0) < 3.0);
    }

    // Box resting flat across 4 coplanar triangles: one merged 4-point manifold, normal straight down.
    {
        std::vector<ContactManifold> ms;
        collideShapes(*box, {{0.0f, 0.0f, 49.0f}, cyskalyr::Quat::identity()}, *mesh, cyskalyr::RigidTransform::identity(), 2.0f, ms);
        CHECK(ms.size() == 1);
        if (!ms.empty()) {
            CHECK(ms[0].pointCount == 4);
            CHECK(ms[0].normal.z < -0.999f);
            for (uint8_t i = 0; i < ms[0].pointCount; ++i) {
                CHECK(std::fabs(ms[0].points[i].separation + 1.0f) < 0.1f);
            }
        }
    }
}

// --------------------------------------------------------------------------------------------------------
// 2. Box resting on a hull: the clipped face polygon replaces the EPA point => 4 corner contacts, no
//    interior point (was 3 corners + centre, flickering).
// --------------------------------------------------------------------------------------------------------
void testBoxOnHullFourPoints() {
    auto hull = makeHullBox(100.0f, 100.0f, 50.0f);
    BoxShape box(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    for (int k = 0; k < 8; ++k) {
        const float pen = 0.2f + 0.1f * static_cast<float>(k);
        const float yaw = 0.05f * static_cast<float>(k);
        std::vector<ContactManifold> ms;
        collideShapes(*hull, cyskalyr::RigidTransform::identity(), box,
                      {{0.0f, 5.0f * static_cast<float>(k % 3), 100.0f - pen}, cyskalyr::Quat::fromAxisAngle({0.0f, 0.0f, 1.0f}, yaw)},
                      2.0f, ms);
        CHECK(ms.size() == 1);
        if (ms.empty()) continue;
        const auto& m = ms[0];
        CHECK(m.pointCount == 4);
        CHECK(m.normal.z > 0.999f);
        std::set<uint32_t> ids;
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            ids.insert(m.points[i].featureId);
            // Every contact is a box corner: |x|,|y| ~ 50 in the box frame (no interior EPA point).
            const cyskalyr::Vec3 local = m.points[i].localPointB;
            CHECK(std::fabs(std::fabs(local.x) - 50.0f) < 0.1f);
            CHECK(std::fabs(std::fabs(local.y) - 50.0f) < 0.1f);
            CHECK(std::fabs(m.points[i].separation + pen) < 0.1f);
        }
        CHECK(ids.size() == m.pointCount);
    }
    // Speculative (separated) resting configuration also yields the full face patch.
    std::vector<ContactManifold> ms;
    collideShapes(*hull, cyskalyr::RigidTransform::identity(), box, {{0.0f, 0.0f, 100.5f}, cyskalyr::Quat::identity()}, 2.0f, ms);
    CHECK(ms.size() == 1 && ms[0].pointCount == 4);
    if (!ms.empty()) CHECK(std::fabs(ms[0].points[0].separation - 0.5f) < 1e-2f);
}

// --------------------------------------------------------------------------------------------------------
// 3. Compound chair: unique feature ids across children and lever arms in the BODY frame.
// --------------------------------------------------------------------------------------------------------
std::shared_ptr<CompoundShape> makeChair() {
    std::vector<SubShape> parts;
    auto leg = std::make_shared<BoxShape>(cyskalyr::Vec3{5.0f, 5.0f, 25.0f});
    const float lx[4] = {-25.0f, -25.0f, 25.0f, 25.0f};
    const float ly[4] = {-25.0f, 25.0f, -25.0f, 25.0f};
    for (int i = 0; i < 4; ++i) {
        SubShape s;
        s.shape = leg;
        s.localTransform.translation = {lx[i], ly[i], -25.0f};
        parts.push_back(s);
    }
    SubShape seat;
    seat.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{32.0f, 32.0f, 4.0f});
    seat.localTransform.translation = {0.0f, 0.0f, 4.0f};
    parts.push_back(seat);
    return std::make_shared<CompoundShape>(std::move(parts));
}

void testCompoundChair() {
    auto chair = makeChair();
    auto floor = std::make_shared<BoxShape>(cyskalyr::Vec3{1000.0f, 1000.0f, 50.0f});

    // Narrow phase: chair standing on the floor, rotated about Z so lever-arm errors would show.
    const cyskalyr::RigidTransform tfChair{{0.0f, 0.0f, 50.0f - 0.3f}, cyskalyr::Quat::fromAxisAngle({0.0f, 0.0f, 1.0f}, 0.7f)};
    const cyskalyr::RigidTransform tfFloor{{0.0f, 0.0f, -50.0f}, cyskalyr::Quat::identity()};
    std::vector<ContactManifold> ms;
    collideShapes(*chair, tfChair, *floor, tfFloor, 2.0f, ms);
    CHECK(ms.size() == 4);
    std::set<uint32_t> ids;
    size_t total = 0;
    for (const auto& m : ms) {
        CHECK(m.pointCount == 4);
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            ids.insert(m.points[i].featureId);
            ++total;
            // localPointA must be expressed in the chair BODY frame (solver rotates it by the body rotation).
            const cyskalyr::Vec3 back = cyskalyr::transformPoint(tfChair, m.points[i].localPointA);
            CHECK(cyskalyr::length(back - m.points[i].worldPointA) < 1e-2f);
            const cyskalyr::Vec3 backB = cyskalyr::transformPoint(tfFloor, m.points[i].localPointB);
            CHECK(cyskalyr::length(backB - m.points[i].worldPointB) < 1e-2f);
        }
    }
    CHECK(ids.size() == total);

    // Floor as A (compound on side B): same guarantees.
    ms.clear();
    collideShapes(*floor, tfFloor, *chair, tfChair, 2.0f, ms);
    CHECK(ms.size() == 4);
    ids.clear();
    total = 0;
    for (const auto& m : ms) {
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            ids.insert(m.points[i].featureId);
            ++total;
            CHECK(cyskalyr::length(cyskalyr::transformPoint(tfChair, m.points[i].localPointB) - m.points[i].worldPointB) < 1e-2f);
        }
    }
    CHECK(ids.size() == total);

    // Dynamics: the chair dropped on the floor stands still and upright.
    const auto r = dropOnto(floor, {{0.0, 0.0, -50.0}, cyskalyr::Quat::identity()}, chair,
                            {{0.0, 0.0, 80.0}, cyskalyr::Quat::fromAxisAngle({0.0f, 0.0f, 1.0f}, 0.7f)}, 180);
    CHECK(r.finite);
    CHECK(std::fabs(r.pose.translation.z - 50.0) < 3.0);
    CHECK(cyskalyr::rotate(r.pose.rotation, cyskalyr::Vec3::unitZ()).z > 0.999f);
    CHECK(r.lateSpeed < 5.0f);
}

// --------------------------------------------------------------------------------------------------------
// 4. Tangent contact: GJK ends on the boundary (origin on the Minkowski surface); EPA must still return the
//    outward normal (A -> B), never an inverted one.
// --------------------------------------------------------------------------------------------------------
void testTangentEpaNormal() {
    auto hullA = makeHullBox(50.0f, 50.0f, 50.0f);
    auto hullB = makeHullBox(50.0f, 50.0f, 50.0f);
    const cyskalyr::Vec3 dirs[6] = {{0, 0, 1}, {0, 0, -1}, {0, 1, 0}, {0, -1, 0}, {1, 0, 0}, {-1, 0, 0}};
    for (const cyskalyr::Vec3& d : dirs) {
        for (int k = 0; k < 3; ++k) {
            const cyskalyr::Vec3 lateral = (cyskalyr::abs(d.z) > 0.5f) ? cyskalyr::Vec3{-7.0f * static_cast<float>(k), 10.0f * static_cast<float>(k), 0.0f}
                                                         : cyskalyr::Vec3{0.0f, 0.0f, 13.0f * static_cast<float>(k)};
            const cyskalyr::RigidTransform tfA = cyskalyr::RigidTransform::identity();
            const cyskalyr::RigidTransform tfB{d * 100.0f + lateral, cyskalyr::Quat::identity()}; // exactly touching
            const GjkConvex a = GjkConvex::fromShapeFull(*hullA, tfA);
            const GjkConvex b = GjkConvex::fromShapeFull(*hullB, tfB);
            const GjkResult g = gjkDistance(a, b);
            CHECK(g.intersecting || g.coreDistance < 1e-2f);
            if (g.intersecting) {
                EpaResult e{};
                CHECK(epaPenetration(a, b, g, e));
                CHECK(cyskalyr::dot(e.normal, d) > 0.99f);
                CHECK(e.depth < 0.1f);
            }
            std::vector<ContactManifold> ms;
            collideShapes(*hullA, tfA, *hullB, tfB, 1.0f, ms);
            CHECK(ms.size() == 1);
            if (!ms.empty()) {
                CHECK(cyskalyr::dot(ms[0].normal, d) > 0.99f);
                CHECK(ms[0].pointCount == 4);
            }
        }
    }
    // Sphere core exactly touching a hull face from below.
    SphereShape s(25.0f);
    std::vector<ContactManifold> ms;
    collideShapes(*hullA, cyskalyr::RigidTransform::identity(), s, {{20.0f, 10.0f, -75.0f}, cyskalyr::Quat::identity()}, 1.0f, ms);
    CHECK(ms.size() == 1 && ms[0].normal.z < -0.99f);
}

// --------------------------------------------------------------------------------------------------------
// 5. Speculative gap: exact GJK distance, normal and witness points (was a lower bound from the first
//    separating direction).
// --------------------------------------------------------------------------------------------------------
void testSpeculativeGapAccuracy() {
    auto hull = makeHullBox(50.0f, 50.0f, 50.0f);
    // Corner of B (rotated about the X + Y diagonal) above the top face of A.
    const cyskalyr::Quat rot = cyskalyr::Quat::fromAxisAngle(cyskalyr::normalizeOr(cyskalyr::Vec3{1.0f, 1.0f, 0.0f}, cyskalyr::Vec3::zero(), 1e-6f), 0.6154797f); // vertex down
    // Measure B's lowest point along -Z from its support.
    const cyskalyr::Vec3 sup = cyskalyr::rotate(rot, hull->support(cyskalyr::inverseRotate(rot, cyskalyr::Vec3{0.0f, 0.0f, -1.0f})));
    const float gap = 3.7f;
    const cyskalyr::RigidTransform tfB{{-5.0f, 10.0f, 50.0f - sup.z + gap}, rot};
    std::vector<ContactManifold> ms;
    collideShapes(*hull, cyskalyr::RigidTransform::identity(), *hull, tfB, 10.0f, ms);
    CHECK(ms.size() == 1);
    if (!ms.empty()) {
        float minSep = 1e9f;
        for (uint8_t i = 0; i < ms[0].pointCount; ++i) minSep = (cyskalyr::min)(minSep, ms[0].points[i].separation);
        CHECK(std::fabs(minSep - gap) < 2e-2f);
        CHECK(ms[0].normal.z > 0.999f);
    }

    // Edge-edge diagonal gap with a known analytic answer: two boxes offset diagonally in YZ.
    const GjkConvex a = GjkConvex::fromShapeFull(*hull, cyskalyr::RigidTransform::identity());
    const GjkConvex b = GjkConvex::fromShapeFull(*hull, {{0.0f, 130.0f, 120.0f}, cyskalyr::Quat::identity()});
    const GjkResult g = gjkDistance(a, b);
    CHECK(!g.intersecting);
    const float expected = std::sqrt(30.0f * 30.0f + 20.0f * 20.0f);
    CHECK(std::fabs(g.coreDistance - expected) < 1e-2f);
    CHECK(cyskalyr::length(g.coreB - g.coreA) - expected < 1e-2f);
    CHECK(std::fabs(g.coreA.y - 50.0f) < 1e-2f && std::fabs(g.coreA.z - 50.0f) < 1e-2f);
    CHECK(cyskalyr::dot(g.normal, cyskalyr::normalizeOr(cyskalyr::Vec3{0.0f, 30.0f, 20.0f}, cyskalyr::Vec3::zero(), 1e-6f)) > 0.9999f);

    // Capsule core vs box: exact gap through the core proxy, and a near-tangent pair converges.
    CapsuleShape cap(20.0f, 50.0f);
    BoxShape box(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    ms.clear();
    collideShapes(box, cyskalyr::RigidTransform::identity(), cap,
                  {{0.0f, 0.0f, 50.0f + 20.0f + 5.0f}, cyskalyr::Quat::fromAxisAngle({1.0f, 0.0f, 0.0f}, 1.5707963f)}, 10.0f, ms);
    CHECK(ms.size() == 1);
    if (!ms.empty()) {
        CHECK(ms[0].pointCount == 2); // lying flat: segment clipped against the box face
        for (uint8_t i = 0; i < ms[0].pointCount; ++i) CHECK(std::fabs(ms[0].points[i].separation - 5.0f) < 1e-2f);
    }
    const GjkConvex t1 = GjkConvex::fromShapeFull(box, cyskalyr::RigidTransform::identity());
    const GjkConvex t2 = GjkConvex::fromShapeFull(box, {{0.0f, 100.0f + 1e-2f, 99.9f}, cyskalyr::Quat::fromAxisAngle({0.0f, 0.0f, 1.0f}, 1e-3f)});
    const GjkResult gt = gjkDistance(t1, t2);
    CHECK(gt.iterations < 64u);
}

// --------------------------------------------------------------------------------------------------------
// 6. Sphere vs triangle: when the normal is snapped to the face normal (inactive edge) the separation is the
//    plane distance minus the radius (was the feature distance => penetration underestimated).
// --------------------------------------------------------------------------------------------------------
void testSphereTriangleDepth() {
    cook::MeshInput quad;
    quad.vertices = {{-200.0f, -200.0f, 0.0f}, {-200.0f, 200.0f, 0.0f}, {200.0f, -200.0f, 0.0f}, {200.0f, 200.0f, 0.0f}};
    quad.indices = {0, 2, 1, 1, 2, 3}; // shared diagonal (2-1) is an inactive flat seam
    auto mesh = cook::cookTriangleMesh(quad).value;
    SphereShape sphere(50.0f);
    // Centre 40 cm above the plane, 15 cm off the diagonal: for one triangle the closest feature is the seam.
    const cyskalyr::Vec3 onDiag{0.0f, 0.0f, 0.0f};
    const cyskalyr::Vec3 off = cyskalyr::normalizeOr(cyskalyr::Vec3{1.0f, 1.0f, 0.0f}, cyskalyr::Vec3::zero(), 1e-6f) * 15.0f;
    const cyskalyr::RigidTransform tfS{onDiag + off + cyskalyr::Vec3{0.0f, 0.0f, 40.0f}, cyskalyr::Quat::identity()};
    std::vector<ContactManifold> ms;
    collideShapes(sphere, tfS, *mesh, cyskalyr::RigidTransform::identity(), 2.0f, ms);
    CHECK(!ms.empty());
    for (const auto& m : ms) {
        CHECK(m.normal.z < -0.999f);
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            CHECK(std::fabs(m.points[i].separation + 10.0f) < 1e-2f);
        }
    }
}

// --------------------------------------------------------------------------------------------------------
// 7. Heightfield: "infinite" rays (FLT_MAX / +inf) hit, and the 2D DDA matches the brute-force reference.
// --------------------------------------------------------------------------------------------------------
void testHeightfieldRaycast() {
    constexpr uint32_t W = 29;
    constexpr uint32_t H = 33;
    std::vector<float> samples(W * H);
    for (uint32_t y = 0; y < H; ++y) {
        for (uint32_t x = 0; x < W; ++x) {
            samples[y * W + x] = 150.0f * cyskalyr::sin(0.37f * static_cast<float>(y)) * cyskalyr::cos(0.23f * static_cast<float>(x))
                + 5.0f * static_cast<float>((y * 7 + x * 13) % 5);
        }
    }
    HeightFieldShape hf(W, H, 125.0f, 75.0f, samples);

    // Infinite rays from far outside the bounds.
    const float infT[2] = {std::numeric_limits<float>::max(), std::numeric_limits<float>::infinity()};
    for (float maxT : infT) {
        LocalRayHit h{};
        CHECK(hf.raycastLocal({1200.0f, 1000.0f, 1.0e8f}, {0.0f, 0.0f, -1.0f}, maxT, h));
        LocalRayHit ref{};
        CHECK(hf.raycastBruteForceLocal({1200.0f, 1000.0f, 1.0e8f}, {0.0f, 0.0f, -1.0f}, maxT, ref));
        CHECK(std::fabs(h.t - ref.t) <= 1.0f); // t ~ 1e8 cm: float ulp is 8
        LocalRayHit h2{};
        const cyskalyr::Vec3 d2 = cyskalyr::normalizeOr(cyskalyr::Vec3{0.8f, 1.0f, -0.3f}, cyskalyr::Vec3::zero(), 1e-6f);
        CHECK(hf.raycastLocal(cyskalyr::Vec3{-16000.0f, -20000.0f, 6000.0f}, d2, maxT, h2)
              == hf.raycastBruteForceLocal(cyskalyr::Vec3{-16000.0f, -20000.0f, 6000.0f}, d2, maxT, ref));
    }

    // DDA vs brute force over many rays (diagonal, axis-aligned, grazing, starting inside / outside).
    int compared = 0;
    for (int i = 0; i < 400; ++i) {
        const float fi = static_cast<float>(i);
        const cyskalyr::Vec3 origin{
            -300.0f + 3800.0f * (0.5f + 0.5f * cyskalyr::cos(fi * 1.3f)),
            -300.0f + 3000.0f * (0.5f + 0.5f * cyskalyr::sin(fi * 1.7f)),
            400.0f + 200.0f * cyskalyr::cos(fi * 0.9f),
        };
        cyskalyr::Vec3 dir{cyskalyr::cos(fi * 3.1f), cyskalyr::sin(fi * 2.3f), -0.15f - 0.85f * (0.5f + 0.5f * cyskalyr::sin(fi * 0.7f))};
        if (i % 10 == 0) dir = {0.0f, 1.0f, -0.05f};
        if (i % 10 == 1) dir = {-1.0f, 0.0f, -0.05f};
        if (i % 10 == 2) dir = {0.0f, 0.0f, -1.0f};
        dir = cyskalyr::normalizeOr(dir, cyskalyr::Vec3::zero(), 1e-6f);
        const float maxT = (i % 3 == 0) ? std::numeric_limits<float>::max() : 8000.0f;
        LocalRayHit a{}, b{};
        const bool ha = hf.raycastLocal(origin, dir, maxT, a);
        const bool hb = hf.raycastBruteForceLocal(origin, dir, maxT, b);
        CHECK(ha == hb);
        if (ha && hb) {
            CHECK(std::fabs(a.t - b.t) < 1e-2f);
            CHECK(a.subIndex == b.subIndex || std::fabs(a.t - b.t) < 1e-3f);
            ++compared;
        }
    }
    if (compared <= 100) std::cerr << "heightfield DDA compared hits: " << compared << "\n";
    CHECK(compared > 100);

    // Query box far outside / huge never hits float->int UB and enumerates the clamped range only.
    uint32_t count = 0;
    hf.queryAabbLocal({{-1e32f, -1e32f, -1e32f}, {1e32f, 1e32f, 1e32f}},
                      [&](const cyskalyr::Vec3&, const cyskalyr::Vec3&, const cyskalyr::Vec3&, uint32_t) { ++count; });
    CHECK(count == (W - 1) * (H - 1) * 2);

    // Active edges: flat terrain => interior seams inactive, borders active; a sharp ridge stays active.
    HeightFieldShape flat(4, 4, 100.0f, 100.0f, std::vector<float>(16, 0.0f));
    const HeightFieldTriangle t00 = flat.cellTriangle(0, 0, 0);
    CHECK((t00.activeEdges & 0x1u) != 0); // border y = 0
    CHECK((t00.activeEdges & 0x4u) != 0); // border x = 0
    CHECK((t00.activeEdges & 0x2u) == 0); // flat diagonal
    const HeightFieldTriangle t11 = flat.cellTriangle(1, 1, 1);
    CHECK(t11.activeEdges == 0u);
    std::vector<float> ridge(16, 0.0f);
    for (uint32_t x = 0; x < 4; ++x) ridge[1 * 4 + x] = 100.0f; // ridge along y = 1
    HeightFieldShape ridged(4, 4, 100.0f, 100.0f, ridge);
    CHECK((ridged.cellTriangle(1, 1, 0).activeEdges & 0x1u) != 0); // edge y = 1 of cell (1, 1) sits on the ridge
}

// --------------------------------------------------------------------------------------------------------
// 8. Long shape cast vs a thin wall: no tunnelling, exact TOI and the wall normal (not a probe ray normal).
// --------------------------------------------------------------------------------------------------------
void testLongShapeCast() {
    SceneQueries scene;
    auto wall = std::make_shared<BoxShape>(cyskalyr::Vec3{500.0f, 0.5f, 500.0f});
    QueryBodyEntry e{};
    e.bodyId = BodyId{1, 1};
    e.transform = {{0.0, 50000.0, 0.0}, cyskalyr::Quat::identity()};
    e.layer = BroadPhaseLayer::Static;
    e.filter = {CollisionChannel::WorldStatic, kAllChannelsMask, 0};
    e.simpleShape = wall;
    {
        auto lock = scene.lockForWrite();
        scene.upsertBody(e);
    }
    QueryFilter qf{};
    qf.filter = {CollisionChannel::WorldDynamic, kAllChannelsMask, 0};

    SphereShape sphere(10.0f);
    ShapeCastHit hit{};
    CHECK(scene.shapeCast(sphere, {{20.0, 0.0, 30.0}, cyskalyr::Quat::identity()}, {0.0f, 1.0f, 0.0f}, 100000.0f, qf, hit));
    CHECK(hit.bodyId == e.bodyId);
    CHECK(std::fabs(hit.fraction * 100000.0f - (50000.0f - 0.5f - 10.0f)) < 1.0f);
    CHECK(hit.normal.y < -0.999f);
    CHECK(std::fabs(static_cast<float>(hit.position.y) - 49999.5f) < 1.0f);

    // Box hitting the wall's vertical edge obliquely: the GJK witness normal at TOI, not a centre ray.
    BoxShape cube(cyskalyr::Vec3{25.0f, 25.0f, 25.0f});
    const cyskalyr::Vec3 dir = cyskalyr::normalizeOr(cyskalyr::Vec3{0.4f, 1.0f, 0.0f}, cyskalyr::Vec3::zero(), 1e-6f);
    ShapeCastHit hb{};
    CHECK(scene.shapeCast(cube, {{-20500.0, 0.0, 0.0}, cyskalyr::Quat::identity()}, dir, 100000.0f, qf, hb));
    if (hb.bodyId == e.bodyId) {
        CHECK(cyskalyr::dot(hb.normal, dir) < 0.0f);
        CHECK(std::fabs(cyskalyr::length(hb.normal) - 1.0f) < 1e-4f);
    }

    // Wall behind the start is never reported; overlapping response and trigger shapes do not block.
    ShapeCastHit back{};
    CHECK(!scene.shapeCast(sphere, {{0.0, 0.0, 0.0}, cyskalyr::Quat::identity()}, {0.0f, -1.0f, 0.0f}, 100000.0f, qf, back));
    QueryFilter overlapOnly = qf;
    overlapOnly.filter = {CollisionChannel::WorldDynamic, kNoChannelsMask, kAllChannelsMask};
    ShapeCastHit ov{};
    CHECK(!scene.shapeCast(sphere, {{20.0, 0.0, 30.0}, cyskalyr::Quat::identity()}, {0.0f, 1.0f, 0.0f}, 100000.0f, overlapOnly, ov));

    // Mesh target: sweep straight down onto a mesh floor far below.
    auto mesh = cook::cookTriangleMesh(makeFlatGrid(4, 200.0f, 0.0f, -400.0f)).value;
    QueryBodyEntry me{};
    me.bodyId = BodyId{2, 1};
    me.transform = {{0.0, 0.0, -30000.0}, cyskalyr::Quat::identity()};
    me.layer = BroadPhaseLayer::Static;
    me.filter = e.filter;
    me.simpleShape = mesh;
    {
        auto lock = scene.lockForWrite();
        scene.upsertBody(me);
    }
    ShapeCastHit mh{};
    CHECK(scene.shapeCast(sphere, {{70.0, 30.0, 0.0}, cyskalyr::Quat::identity()}, {0.0f, 0.0f, -1.0f}, 40000.0f, qf, mh));
    CHECK(mh.bodyId == me.bodyId);
    CHECK(std::fabs(mh.fraction * 40000.0f - 29990.0f) < 1.0f);
    CHECK(mh.normal.z > 0.999f);
}

// --------------------------------------------------------------------------------------------------------
// 9. BVH: a tree deeper than the traversal stack is detected at construction and served by the exact
//    brute-force path (never silently dropping subtrees); a valid deep chain is traversed fully.
// --------------------------------------------------------------------------------------------------------
std::shared_ptr<TriangleMeshShape> makeChainMesh(uint32_t depth) {
    std::vector<cyskalyr::Vec3> verts;
    std::vector<MeshTriangle> tris;
    for (uint32_t i = 0; i <= depth; ++i) {
        const float y = 100.0f * static_cast<float>(i);
        const uint32_t b = static_cast<uint32_t>(verts.size());
        verts.push_back({0.0f, y, 0.0f});
        verts.push_back({100.0f, y, 0.0f});
        verts.push_back({0.0f, y + 90.0f, 0.0f});
        MeshTriangle t{};
        t.i0 = b;
        t.i1 = b + 1;
        t.i2 = b + 2;
        tris.push_back(t);
    }
    // Node i: child 0 = leaf(tri i), child 1 = node i+1 (last node: leaf(depth) only). Degenerate chain.
    std::vector<Bvh8Node> nodes(depth);
    for (uint32_t i = 0; i < depth; ++i) {
        nodes[i].childRef[0] = Bvh8Node::makeLeaf(i, 1);
        if (i + 1 < depth) {
            nodes[i].childRef[1] = i + 1;
        } else {
            nodes[i].childRef[1] = Bvh8Node::makeLeaf(depth, 1);
        }
        nodes[i].childCount = 2;
    }
    cyskalyr::Aabb bounds = cyskalyr::Aabb::empty();
    for (const auto& v : verts) bounds.expand(v);
    auto mesh = std::make_shared<TriangleMeshShape>(verts, tris, std::vector<Vec2>{}, nodes, std::vector<Bvh4Node>{}, bounds);
    (void)mesh->refitVertices(verts); // computes the node bounds for usable trees
    return mesh;
}

// The quantised BVH8: every stored box contains what it stands for, a box query answers what the triangles
// themselves answer (the brute-force set) on both node tests, and a refit keeps both true.
void testQuantizedBvh() {
    cook::MeshInput in = makeFlatGrid(40, 37.5f, 0.0f, -700.0f);
    uint32_t seed = 2463534242u;
    auto next = [&seed](float lo, float hi) {
        seed = seed * 1664525u + 1013904223u;
        return lo + (hi - lo) * static_cast<float>(seed >> 8) * (1.0f / 16777216.0f);
    };
    for (auto& v : in.vertices) {
        v.z = next(-60.0f, 60.0f) + 0.01f * v.x;
    }
    auto mesh = cook::cookTriangleMesh(in).value;
    CHECK(mesh != nullptr);
    if (!mesh) return;
    CHECK(mesh->bvh8Usable());
    CHECK(sizeof(QuantizedBvh8Node) == 128);

    auto boxesHold = [&]() {
        const auto& nodes = mesh->bvh8Nodes();
        const auto& verts = mesh->vertices();
        const auto& tris = mesh->triangles();
        // The exact box of the triangles under each node (children come after their parent).
        std::vector<cyskalyr::Aabb> exact(nodes.size(), cyskalyr::Aabb::empty());
        const Bvh8Grid& grid = mesh->bvh8Grid();
        CHECK(grid.valid());
        for (size_t idx = nodes.size(); idx-- > 0;) {
            CHECK(nodes[idx].slotsWellFormed());
            for (uint32_t c = 0; c < nodes[idx].childCount(); ++c) {
                const uint32_t ref = nodes[idx].childRef[c];
                if (Bvh8Node::isLeaf(ref)) {
                    for (uint32_t k = 0; k < Bvh8Node::leafCount(ref); ++k) {
                        const MeshTriangle& t = tris[Bvh8Node::leafFirst(ref) + k];
                        for (uint32_t vi : {t.i0, t.i1, t.i2}) exact[idx].expand(verts[vi]);
                    }
                } else {
                    exact[idx].expand(exact[ref].lower);
                    exact[idx].expand(exact[ref].upper);
                }
            }
        }
        for (const auto& node : nodes) {
            for (uint32_t c = 0; c < node.childCount(); ++c) {
                // The stored box in mesh coordinates, in double: exact.
                double lo[3], hi[3];
                for (int a = 0; a < 3; ++a) {
                    const double step = std::ldexp(1.0, grid.exponent[a]);
                    lo[a] = static_cast<double>(grid.origin[a]) + static_cast<double>(node.lower[a][c]) * step;
                    hi[a] = static_cast<double>(grid.origin[a]) + static_cast<double>(node.upper[a][c]) * step;
                }
                // What the child stands for: the vertices of a leaf, every triangle under an internal node.
                const uint32_t ref = node.childRef[c];
                if (Bvh8Node::isLeaf(ref)) {
                    for (uint32_t k = 0; k < Bvh8Node::leafCount(ref); ++k) {
                        const MeshTriangle& t = tris[Bvh8Node::leafFirst(ref) + k];
                        for (uint32_t vi : {t.i0, t.i1, t.i2}) {
                            for (int a = 0; a < 3; ++a) CHECK(lo[a] <= verts[vi][a] && verts[vi][a] <= hi[a]);
                        }
                    }
                } else {
                    for (int a = 0; a < 3; ++a) {
                        CHECK(lo[a] <= exact[ref].lower[a] && exact[ref].upper[a] <= hi[a]);
                    }
                }
            }
        }
    };
    auto queriesAgree = [&]() {
        const auto& verts = mesh->vertices();
        const auto& tris = mesh->triangles();
        for (int k = 0; k < 600; ++k) {
            // Thin, large, far and vertex-aligned boxes (touching boxes overlap).
            const float h = (k % 5 == 0) ? 0.0f : next(0.5f, (k % 7 == 0) ? 900.0f : 90.0f);
            cyskalyr::Vec3 c{next(-800.0f, 900.0f), next(-800.0f, 900.0f), next(-80.0f, 80.0f)};
            if (k % 3 == 0) c = verts[static_cast<size_t>(k) % verts.size()];
            const cyskalyr::Aabb box{{c.x - h, c.y - h, c.z - 0.5f * h}, {c.x + h, c.y + h, c.z + 0.5f * h}};
            std::vector<uint32_t> expected;
            for (uint32_t t = 0; t < static_cast<uint32_t>(tris.size()); ++t) {
                cyskalyr::Aabb tb = cyskalyr::Aabb::empty();
                tb.expand(verts[tris[t].i0]);
                tb.expand(verts[tris[t].i1]);
                tb.expand(verts[tris[t].i2]);
                if (cyskalyr::overlaps(tb, box)) expected.push_back(t);
            }
            std::vector<uint32_t> portable, wide;
            mesh->queryAabbLocal(box, [&](uint32_t t) { portable.push_back(t); }, CpuBackend::scalar);
            mesh->queryAabbLocal(box, [&](uint32_t t) { wide.push_back(t); }, CpuBackend::automatic);
            CHECK(portable == wide); // same triangles in the same order
            std::sort(portable.begin(), portable.end());
            CHECK(portable == expected);
        }
    };
    boxesHold();
    queriesAgree();

    // Refit on deformed vertices: the boxes still hold, the answers are still the triangles' own.
    std::vector<cyskalyr::Vec3> moved = mesh->vertices();
    for (auto& v : moved) {
        v.z += next(-35.0f, 35.0f);
        v.x += next(-5.0f, 5.0f);
    }
    CHECK(mesh->refitVertices(moved));
    CHECK(mesh->bvh8Usable());
    boxesHold();
    queriesAgree();

    // A vertex the grid cannot hold: the tree is left aside (brute force answers), and comes back.
    std::vector<cyskalyr::Vec3> broken = moved;
    broken[broken.size() / 2].z = std::numeric_limits<float>::infinity();
    CHECK(mesh->refitVertices(broken));
    CHECK(!mesh->bvh8Usable());
    CHECK(mesh->refitVertices(moved));
    CHECK(mesh->bvh8Usable());
    boxesHold();
    queriesAgree();

    // Boxes far from the origin and of very different sizes keep their grids valid.
    cook::MeshInput far = makeFlatGrid(6, 0.001f, 0.0f, 0.0f);
    for (auto& v : far.vertices) {
        v = v + cyskalyr::Vec3{4.0e6f, -2.5e6f, 9.0e5f};
    }
    far.vertices.push_back({-3.0e7f, 2.0e7f, 1.0e7f});
    far.vertices.push_back({-3.0e7f, 2.0e7f + 5.0e6f, 1.0e7f});
    far.vertices.push_back({-3.0e7f + 5.0e6f, 2.0e7f, 1.0e7f + 1.0f});
    const uint32_t b = static_cast<uint32_t>(far.vertices.size()) - 3u;
    far.indices.insert(far.indices.end(), {b, b + 1u, b + 2u});
    mesh = cook::cookTriangleMesh(far).value;
    CHECK(mesh != nullptr);
    if (!mesh) return;
    CHECK(mesh->bvh8Usable());
    boxesHold();
    std::vector<uint32_t> all;
    mesh->queryAabbLocal(cyskalyr::inflated(mesh->localBounds(), 1.0f), [&](uint32_t t) { all.push_back(t); });
    CHECK(all.size() == mesh->triangles().size());
}

void testDeepBvh() {
    for (uint32_t depth : {20u, 30u, 60u, 200u}) {
        auto mesh = makeChainMesh(depth);
        const bool expectUsable = (depth * 7u + 1u) <= static_cast<uint32_t>(TriangleMeshShape::kTraversalStackSize);
        CHECK(mesh->bvh8Usable() == expectUsable);
        uint32_t found = 0;
        mesh->queryAabbLocal(cyskalyr::inflated(mesh->localBounds(), 10.0f), [&](uint32_t) { ++found; });
        CHECK(found == depth + 1);
        // The deepest triangle is still reachable by a ray.
        LocalRayHit h{}, ref{};
        const cyskalyr::Vec3 o{20.0f, 100.0f * static_cast<float>(depth) + 20.0f, 100.0f};
        CHECK(mesh->raycastLocal(o, {0.0f, 0.0f, -1.0f}, 500.0f, h));
        CHECK(mesh->raycastBruteForceLocal(o, {0.0f, 0.0f, -1.0f}, 500.0f, ref));
        CHECK(h.subIndex == ref.subIndex && h.subIndex == depth);
    }
    // Cooked meshes are validated as usable; SIMD overlap traversal returns identical sets on all backends.
    auto grid = cook::cookTriangleMesh(makeFlatGrid(24, 50.0f, 0.0f, -600.0f)).value;
    CHECK(grid->bvh8Usable() && grid->bvh4Usable());
    const cyskalyr::Aabb q{{20.0f, -130.0f, -50.0f}, {330.0f, 210.0f, 50.0f}};
    std::vector<uint32_t> ref;
    grid->queryAabbLocal(q, [&](uint32_t t) { ref.push_back(t); }, CpuBackend::scalar);
    CHECK(!ref.empty());
    for (CpuBackend be : {CpuBackend::sse2, CpuBackend::avx2, CpuBackend::avx512, CpuBackend::neon}) {
        if (!isBackendAvailable(be)) continue;
        std::vector<uint32_t> got;
        grid->queryAabbLocal(q, [&](uint32_t t) { got.push_back(t); }, be);
        CHECK(got == ref);
    }

    // refitVertices recomputes active edges: folding a flat quad into a ridge activates its shared edge.
    cook::MeshInput quad;
    quad.vertices = {{0, 0, 0}, {0, 100, 0}, {100, 0, 0}, {100, 100, 0}};
    quad.indices = {0, 2, 1, 1, 2, 3};
    auto qm = cook::cookTriangleMesh(quad).value;
    bool anyInactive = false;
    for (const auto& t : qm->triangles()) anyInactive |= (t.activeEdges != 0x7u);
    CHECK(anyInactive);
    std::vector<cyskalyr::Vec3> folded = qm->vertices();
    for (auto& v : folded) {
        if (v.x + v.y > 150.0f || v.x + v.y < 50.0f) v.z = -50.0f; // far corners drop: shared diagonal is a ridge
    }
    CHECK(qm->refitVertices(folded));
    for (const auto& t : qm->triangles()) CHECK(t.activeEdges == 0x7u);
}

// --------------------------------------------------------------------------------------------------------
// 10. Concurrency: raycasts from several threads while a writer mutates the scene under lockForWrite().
// --------------------------------------------------------------------------------------------------------
void testConcurrentQueries() {
    SceneQueries scene;
    auto box = std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    QueryBodyEntry ground{};
    ground.bodyId = BodyId{0, 1};
    ground.layer = BroadPhaseLayer::Static;
    ground.simpleShape = std::make_shared<BoxShape>(cyskalyr::Vec3{5000.0f, 5000.0f, 50.0f});
    ground.transform = {{0.0, 0.0, -50.0}, cyskalyr::Quat::identity()};
    {
        auto lock = scene.lockForWrite();
        scene.upsertBody(ground);
    }
    std::atomic<bool> stop{false};
    std::atomic<int> misses{0};
    std::thread writer([&]() {
        for (uint32_t i = 0; i < 4000; ++i) {
            QueryBodyEntry e{};
            e.bodyId = BodyId{1 + (i % 300), 1};
            e.layer = BroadPhaseLayer::Dynamic;
            e.simpleShape = box;
            e.transform = {{0.0, 100.0 * static_cast<double>(i % 40), 1000.0 + 100.0 * static_cast<double>(i % 7)},
                           cyskalyr::Quat::identity()};
            auto lock = scene.lockForWrite();
            if (i % 5 == 4) scene.removeBody(e.bodyId);
            else scene.upsertBody(e);
        }
        stop = true;
    });
    std::vector<std::thread> readers;
    for (int r = 0; r < 3; ++r) {
        readers.emplace_back([&, r]() {
            QueryFilter qf{};
            while (!stop.load()) {
                RaycastHit h{};
                if (!scene.raycast({3000.0, 100.0 * (20.0 + r), 5000.0}, {0.0f, 0.0f, -1.0f}, 10000.0f, qf, h)) {
                    ++misses;
                }
            }
        });
    }
    writer.join();
    for (auto& t : readers) t.join();
    CHECK(misses.load() == 0);
}

// --------------------------------------------------------------------------------------------------------
// 11. Broad phase: O(1) removal keeps the dynamic list consistent; sleeping proxies skip pair finding.
// --------------------------------------------------------------------------------------------------------
void testBroadPhase() {
    MultiLayerBroadPhase bp;
    for (uint32_t i = 0; i < 20; ++i) {
        const cyskalyr::DVec3 c{0.0, static_cast<double>(i) * 50.0, 0.0};
        bp.insert(BroadPhaseLayer::Dynamic, BodyId{i, 1}, cyskalyr::DAabb::fromCenterExtents(c, {40.0, 40.0, 40.0}));
    }
    bp.insert(BroadPhaseLayer::Static, BodyId{100, 1}, cyskalyr::DAabb::fromCenterExtents({0.0, 0.0, -100.0}, {100.0, 10000.0, 70.0}));
    for (uint32_t i = 0; i < 20; i += 3) bp.remove(BroadPhaseLayer::Dynamic, BodyId{i, 1});
    std::vector<BroadPhasePair> pairs;
    bp.computeOverlappingPairs(pairs);
    bool sorted = true;
    for (size_t i = 1; i < pairs.size(); ++i) sorted &= pairs[i - 1] < pairs[i];
    CHECK(sorted);
    for (const auto& p : pairs) {
        CHECK(p.a.index % 3 != 0 || p.a.index == 100);
        CHECK(p.b.index % 3 != 0 || p.b.index == 100);
    }
    const size_t before = pairs.size();
    // Put everything to sleep except body 4: only pairs involving body 4 remain.
    for (uint32_t i = 0; i < 20; ++i) bp.setActive(BodyId{i, 1}, i == 4);
    bp.computeOverlappingPairs(pairs);
    CHECK(!pairs.empty() && pairs.size() < before);
    for (const auto& p : pairs) CHECK(p.a.index == 4 || p.b.index == 4);
    for (uint32_t i = 0; i < 20; ++i) bp.setActive(BodyId{i, 1}, true);
    bp.computeOverlappingPairs(pairs);
    CHECK(pairs.size() == before);
}

// --------------------------------------------------------------------------------------------------------
// 12. Mesh feature ids are unique per body pair and stable across frames; deterministic narrow phase.
// --------------------------------------------------------------------------------------------------------
void testMeshFeatureIds() {
    auto mesh = cook::cookTriangleMesh(makeFlatGrid(6, 50.0f, 0.0f, -150.0f)).value;
    auto hull = makeHullBox(45.0f, 60.0f, 30.0f);
    const cyskalyr::Quat rot = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitX(), 0.05f) * cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitZ(), 0.4f)
        * cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitY(), 0.08f);
    const cyskalyr::RigidTransform tf{{5.0f, 10.0f, 29.0f}, rot};
    std::vector<ContactManifold> a, b;
    collideShapes(*hull, tf, *mesh, cyskalyr::RigidTransform::identity(), 2.0f, a);
    collideShapes(*hull, tf, *mesh, cyskalyr::RigidTransform::identity(), 2.0f, b);
    CHECK(!a.empty());
    CHECK(a.size() == b.size());
    std::set<uint32_t> ids;
    size_t total = 0;
    for (size_t m = 0; m < a.size() && m < b.size(); ++m) {
        CHECK(a[m].pointCount == b[m].pointCount);
        for (uint8_t i = 0; i < a[m].pointCount; ++i) {
            ids.insert(a[m].points[i].featureId);
            ++total;
            CHECK(a[m].points[i].featureId == b[m].points[i].featureId);
            CHECK(a[m].points[i].separation == b[m].points[i].separation);
        }
    }
    CHECK(ids.size() == total);
}

// --------------------------------------------------------------------------------------------------------
// 13. Small hulls keep their real volume / mass (no absolute volume floor); strided refit.
// --------------------------------------------------------------------------------------------------------
void testSmallHullMassAndStridedRefit() {
    auto tiny = makeHullBox(0.2f, 0.2f, 0.2f); // 4 mm cube: 0.064 cm^3
    CHECK(tiny != nullptr);
    if (tiny) {
        CHECK(std::fabs(tiny->volume() - 0.064f) < 1e-3f);
        const MassProperties mp = tiny->computeMassProperties(1e-3f); // water, kg/cm^3
        CHECK(std::fabs(mp.mass - 6.4e-5f) < 1e-6f);
        CHECK(mp.inertia.matrix.c0.x > 0.0f);
    }
    auto big = makeHullBox(300.0f, 100.0f, 200.0f);
    CHECK(std::fabs(big->volume() - 4.8e7f) < 1e3f);

    // Strided refit (interleaved position + extra payload) equals the packed refit.
    struct Particle {
        cyskalyr::Vec3 pos;
        float mass;
        cyskalyr::Vec3 vel;
    };
    auto a = cook::cookTriangleMesh(makeFlatGrid(3, 100.0f, 0.0f, 0.0f)).value;
    auto b = cook::cookTriangleMesh(makeFlatGrid(3, 100.0f, 0.0f, 0.0f)).value;
    std::vector<cyskalyr::Vec3> packed = a->vertices();
    std::vector<Particle> inter(packed.size());
    for (size_t i = 0; i < packed.size(); ++i) {
        packed[i].z = 10.0f * static_cast<float>(i % 3);
        inter[i] = Particle{packed[i], 1.0f, cyskalyr::Vec3::zero()};
    }
    CHECK(a->refitVertices(packed));
    CHECK(b->refitVertices(&inter[0].pos, inter.size(), sizeof(Particle)));
    bool same = true;
    for (size_t i = 0; i < packed.size(); ++i) same &= (a->vertices()[i].z == b->vertices()[i].z);
    CHECK(same);
    CHECK(!b->refitVertices(&inter[0].pos, inter.size(), 4)); // stride smaller than a cyskalyr::Vec3 is rejected
}

// --------------------------------------------------------------------------------------------------------
// 16. The dedicated tests that replace GJK and EPA: hull against hull and hull against triangle by separating
//     axes, box against capsule in the frame of the box. Each is compared with the signed distance of GJK and
//     EPA on random pairs between 3 cm of overlap and 4 cm apart (speculative distance 2 cm).
// --------------------------------------------------------------------------------------------------------
struct Lcg {
    uint32_t state;
    float next(float lo, float hi) {
        state = state * 1664525u + 1013904223u;
        return lo + (hi - lo) * (static_cast<float>(state >> 8) / 16777216.0f);
    }
};

cyskalyr::Quat randomRotation(Lcg& rng) {
    const cyskalyr::Vec3 axis = cyskalyr::normalizeOr(
        cyskalyr::Vec3{rng.next(-1.0f, 1.0f), rng.next(-1.0f, 1.0f), rng.next(-1.0f, 1.0f)}, cyskalyr::Vec3::unitZ(), 1e-3f);
    return cyskalyr::Quat::fromAxisAngle(axis, rng.next(-3.1f, 3.1f));
}

std::shared_ptr<ConvexHullShape> makeRandomHull(Lcg& rng, float radius, int points) {
    std::vector<cyskalyr::Vec3> pts;
    for (int i = 0; i < points; ++i) {
        const float u = rng.next(-1.0f, 1.0f);
        const float a = rng.next(0.0f, 6.2831853f);
        const float r = radius * rng.next(0.75f, 1.0f);
        const float c = std::sqrt((std::max)(0.0f, 1.0f - u * u));
        pts.push_back({r * c * std::cos(a), r * c * std::sin(a) * 0.8f, r * u * 0.7f});
    }
    return cook::cookConvexHull(pts).value;
}

// B placed along a random direction so that the gap along it is `gap` (the shapes are at least that far apart).
cyskalyr::RigidTransform placeAlong(Lcg& rng, const Shape& a, const cyskalyr::RigidTransform& tfA, const Shape& b, float gap) {
    cyskalyr::RigidTransform tfB{cyskalyr::Vec3::zero(), randomRotation(rng)};
    const cyskalyr::Vec3 dir = cyskalyr::normalizeOr(
        cyskalyr::Vec3{rng.next(-1.0f, 1.0f), rng.next(-1.0f, 1.0f), rng.next(-1.0f, 1.0f)}, cyskalyr::Vec3::unitX(), 1e-3f);
    const cyskalyr::Vec3 localA = cyskalyr::inverseTransformDirection(tfA, dir);
    const cyskalyr::Vec3 localB = cyskalyr::inverseTransformDirection(tfB, -dir);
    const float reach = cyskalyr::dot(a.support(localA), localA) + cyskalyr::dot(b.support(localB), localB);
    tfB.translation = tfA.translation + dir * (reach + gap);
    return tfB;
}

float minSeparation(const ContactManifold& m) {
    float s = std::numeric_limits<float>::max();
    for (uint8_t i = 0; i < m.pointCount; ++i) s = (cyskalyr::min)(s, m.points[i].separation);
    return s;
}

void testDedicatedConvexTests() {
    constexpr float kSpec = 2.0f;
    Lcg rng{0xC0FFEEu};

    // The data of the separating-axis test of a cube: a closed surface (Euler), every edge on its two faces.
    {
        const auto cube = makeHullBox(50.0f, 50.0f, 50.0f);
        const ConvexHullShape::SatData* sat = cube->satData();
        CHECK(sat != nullptr);
        if (sat) {
            CHECK(sat->vertexCount == 8);
            CHECK(sat->vertexCount + sat->faceCount == sat->edges.size() + 2);
            CHECK(std::fabs(sat->innerRadius - 50.0f) < 0.5f);
            bool onFaces = true;
            for (const ConvexHullShape::Edge& e : sat->edges) {
                for (const uint16_t f : {e.f0, e.f1}) {
                    for (const uint16_t v : {e.v0, e.v1}) {
                        const float h = sat->planeX[f] * sat->vertexX[v] + sat->planeY[f] * sat->vertexY[v] + sat->planeZ[f] * sat->vertexZ[v] - sat->planeD[f];
                        onFaces &= std::fabs(h) < 1e-2f;
                    }
                }
            }
            CHECK(onFaces);
        }
    }

    std::vector<std::shared_ptr<ConvexHullShape>> hulls;
    for (int i = 0; i < 6; ++i) hulls.push_back(makeRandomHull(rng, rng.next(20.0f, 40.0f), 12 + (i % 3) * 8));
    for (const auto& h : hulls) CHECK(h != nullptr && h->satData() != nullptr);

    // Hull against hull. The test measures the separation along the faces and the crossed edges only, which is
    // the depth of a penetration and a lower bound of a distance (0.6 cm under it at worst on such hulls): a
    // pair clearly in reach must touch, a pair clearly out of reach must not, and the normal of a penetration is
    // within 45 degrees of the direction of least depth (a face carries the manifold of a nearby edge axis).
    {
        int touching = 0;
        int penetrating = 0;
        int wrong = 0;
        int badNormal = 0;
        std::vector<ContactManifold> ms;
        for (int i = 0; i < 6000; ++i) {
            const ConvexHullShape& a = *hulls[static_cast<size_t>(i % 6)];
            const ConvexHullShape& b = *hulls[static_cast<size_t>((i / 6) % 6)];
            const cyskalyr::RigidTransform tfA{{rng.next(-300.0f, 300.0f), rng.next(-300.0f, 300.0f), rng.next(0.0f, 300.0f)}, randomRotation(rng)};
            const cyskalyr::RigidTransform tfB = placeAlong(rng, a, tfA, b, rng.next(-3.0f, 4.0f));
            ConvexDistanceResult dr{};
            const bool known = convexSignedDistance(GjkConvex::fromShapeCore(a, tfA), GjkConvex::fromShapeCore(b, tfB), 100.0f, dr);
            ms.clear();
            collideShapes(a, tfA, b, tfB, kSpec, ms);
            if (!known) continue;
            if (!ms.empty()) ++touching;
            if (dr.separation < kSpec - 1.0f && ms.size() != 1) ++wrong;
            if (dr.separation > kSpec + 1.0f && !ms.empty()) ++wrong;
            if (dr.separation < -0.1f && ms.size() == 1) {
                ++penetrating;
                if (cyskalyr::dot(ms[0].normal, dr.normal) < 0.6f) ++badNormal;
            }
        }
        CHECK(touching > 1000);
        CHECK(penetrating > 200);
        CHECK(wrong == 0);
        CHECK(badNormal == 0);
    }

    // Hull against one triangle of a mesh, from the front.
    {
        cook::MeshInput oneTri;
        oneTri.vertices = {{0.0f, 0.0f, 0.0f}, {150.0f, 0.0f, 20.0f}, {30.0f, 120.0f, -10.0f}};
        oneTri.indices = {0, 1, 2};
        const auto mesh = cook::cookTriangleMesh(oneTri).value;
        const cyskalyr::Vec3 n = cyskalyr::normalizeOr(
            cyskalyr::cross(oneTri.vertices[1] - oneTri.vertices[0], oneTri.vertices[2] - oneTri.vertices[0]), cyskalyr::Vec3::unitZ(), 1e-6f);
        int touching = 0;
        int wrong = 0;
        std::vector<ContactManifold> ms;
        for (int i = 0; i < 4000; ++i) {
            const ConvexHullShape& a = *hulls[static_cast<size_t>(i % 6)];
            cyskalyr::RigidTransform tfA{cyskalyr::Vec3::zero(), randomRotation(rng)};
            const float u = rng.next(0.0f, 1.0f);
            const float v = rng.next(0.0f, 1.0f - u);
            const cyskalyr::Vec3 base = oneTri.vertices[0] + (oneTri.vertices[1] - oneTri.vertices[0]) * u + (oneTri.vertices[2] - oneTri.vertices[0]) * v;
            const cyskalyr::Vec3 down = cyskalyr::inverseTransformDirection(tfA, -n);
            tfA.translation = base + n * (cyskalyr::dot(a.support(down), down) + rng.next(-3.0f, 4.0f));
            ConvexDistanceResult dr{};
            const bool known = convexSignedDistance(GjkConvex::fromShapeCore(a, tfA), GjkConvex::fromPoints(oneTri.vertices.data(), 3), 100.0f, dr);
            ms.clear();
            collideShapes(a, tfA, *mesh, cyskalyr::RigidTransform::identity(), kSpec, ms);
            if (!known) continue;
            if (!ms.empty()) ++touching;
            if (dr.separation < kSpec - 1.0f && ms.empty()) ++wrong;
            if (dr.separation > kSpec + 1.0f && !ms.empty()) ++wrong;
        }
        CHECK(touching > 1000);
        CHECK(wrong == 0);
    }

    // Box against capsule: the distance and the direction of GJK for a single point of contact, never deeper
    // than EPA in a penetration, and the same verdict at the speculative distance.
    {
        int touching = 0;
        int wrong = 0;
        int far = 0;
        std::vector<ContactManifold> ms;
        for (int i = 0; i < 4000; ++i) {
            const cyskalyr::Vec3 half{rng.next(10.0f, 60.0f), rng.next(10.0f, 60.0f), rng.next(10.0f, 60.0f)};
            const BoxShape box(half);
            const CapsuleShape capsule(rng.next(8.0f, 25.0f), rng.next(0.0f, 50.0f));
            const cyskalyr::RigidTransform tfA{{rng.next(-300.0f, 300.0f), rng.next(-300.0f, 300.0f), rng.next(0.0f, 300.0f)}, randomRotation(rng)};
            const cyskalyr::RigidTransform tfB = placeAlong(rng, box, tfA, capsule, rng.next(-3.0f, 4.0f));
            ConvexDistanceResult dr{};
            const bool known = convexSignedDistance(GjkConvex::fromShapeCore(box, tfA), GjkConvex::fromShapeCore(capsule, tfB), 100.0f, dr);
            for (int order = 0; order < 2; ++order) {
                ms.clear();
                if (order == 0) {
                    collideShapes(box, tfA, capsule, tfB, kSpec, ms);
                } else {
                    collideShapes(capsule, tfB, box, tfA, kSpec, ms);
                }
                if (!known) continue;
                const cyskalyr::Vec3 expected = (order == 0) ? dr.normal : -dr.normal;
                if (!ms.empty()) ++touching;
                if (dr.separation < kSpec - 0.02f && ms.size() != 1) ++wrong;
                if (dr.separation > kSpec + 0.02f && !ms.empty()) ++wrong;
                if (ms.size() != 1) continue;
                // The capsule of this test never goes deeper than its radius: its axis stays outside the box, and
                // the contact is the closest points, or the two ends over a face (along the normal of that face,
                // within 18 degrees) when they tell the same distance.
                const bool lyingOnFace = ms[0].pointCount == 2 || cyskalyr::dot(ms[0].normal, expected) < 0.999f;
                if (cyskalyr::dot(ms[0].normal, expected) < 0.94f) ++far;
                if (std::fabs(minSeparation(ms[0]) - dr.separation) > (lyingOnFace ? 0.07f : 0.02f)) ++far;
            }
        }
        CHECK(touching > 400);
        CHECK(wrong == 0);
        CHECK(far == 0);
    }

    // Twenty-seven hulls dropped in columns of three on a mesh come to rest: none through the ground, none
    // still moving.
    {
        PhysicsWorld world(singleThreadConfig());
        BodyDesc g;
        g.motionType = MotionType::Static;
        g.shape = cook::cookTriangleMesh(makeFlatGrid(16, 100.0f, 0.0f, -800.0f)).value;
        (void)world.createBody(g);
        std::vector<BodyId> ids;
        for (int i = 0; i < 27; ++i) {
            BodyDesc d;
            d.motionType = MotionType::Dynamic;
            d.shape = hulls[static_cast<size_t>(i % 6)];
            d.transform.translation = {(i % 3 - 1) * 120.0, ((i / 3) % 3 - 1) * 120.0, 60.0 + 90.0 * (i / 9)};
            d.transform.rotation = randomRotation(rng);
            ids.push_back(world.createBody(d));
        }
        for (int f = 0; f < 900; ++f) world.step(1.0f / 60.0f);
        int asleep = 0;
        bool above = true;
        float fastest = 0.0f;
        for (const BodyId id : ids) {
            const cyskalyr::WorldRigidTransform tf = world.getBodyTransform(id);
            above &= cyskalyr::isFinite(tf.translation) && tf.translation.z > 5.0;
            fastest = (cyskalyr::max)(fastest, cyskalyr::length(world.getBodyLinearVelocity(id)));
            asleep += world.isBodySleeping(id) ? 1 : 0;
        }
        CHECK(above);
        CHECK(fastest < 5.0f); // cm/s
        CHECK(asleep >= 24);
    }
}

} // namespace

int main() {
    testDedicatedConvexTests();
    testSmallHullMassAndStridedRefit();
    testRestingOnMeshAndHeightfield();
    testBoxOnHullFourPoints();
    testCompoundChair();
    testTangentEpaNormal();
    testSpeculativeGapAccuracy();
    testSphereTriangleDepth();
    testHeightfieldRaycast();
    testLongShapeCast();
    testDeepBvh();
    testQuantizedBvh();
    testConcurrentQueries();
    testBroadPhase();
    testMeshFeatureIds();

    if (gFailures == 0) {
        std::cout << "[PASS] AuditCollisionRegression\n";
        return 0;
    }
    return 1;
}
