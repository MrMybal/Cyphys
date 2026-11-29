// Regression tests for the Collision fixes from the 2026-11 code audit.
#include "cyphys/Cyphys.h"
#include "cyphys/collision/Gjk.h"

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

cook::MeshInput makeFlatGrid(int n, float spacing, float y, float origin) {
    cook::MeshInput in;
    for (int z = 0; z <= n; ++z) {
        for (int x = 0; x <= n; ++x) {
            in.vertices.push_back({origin + static_cast<float>(x) * spacing, y, origin + static_cast<float>(z) * spacing});
        }
    }
    for (int z = 0; z < n; ++z) {
        for (int x = 0; x < n; ++x) {
            const uint32_t i00 = static_cast<uint32_t>(z * (n + 1) + x);
            const uint32_t i10 = i00 + 1;
            const uint32_t i01 = i00 + static_cast<uint32_t>(n + 1);
            const uint32_t i11 = i01 + 1;
            in.indices.insert(in.indices.end(), {i00, i01, i10, i10, i01, i11});
        }
    }
    return in;
}

std::shared_ptr<ConvexHullShape> makeHullBox(float hx, float hy, float hz) {
    std::vector<Vec3> pts;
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
    WorldTransform pose;
    float lateSpeed = 0.0f;
    bool finite = true;
};

DropResult dropOnto(std::shared_ptr<const Shape> ground, const WorldTransform& groundTf,
                    std::shared_ptr<const Shape> shape, const WorldTransform& start, int frames) {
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
            r.lateSpeed = math::max(r.lateSpeed, world.getBodyLinearVelocity(id).length());
        }
    }
    r.pose = world.getBodyTransform(id);
    r.finite = r.pose.position.isFinite() && r.pose.rotation.isFinite();
    return r;
}

// --------------------------------------------------------------------------------------------------------
// 1. Box / hull resting on a triangle mesh and on a heightfield (was an access violation: the internal
//    triangle proxy reported ShapeType::ConvexHull and got static_cast to ConvexHullShape).
// --------------------------------------------------------------------------------------------------------
void testRestingOnMeshAndHeightfield() {
    auto mesh = cook::cookTriangleMesh(makeFlatGrid(8, 1.0f, 0.0f, -4.0f)).value;
    std::vector<float> samples(9 * 9, 0.25f);
    auto hf = std::make_shared<HeightFieldShape>(9, 9, 1.0f, 1.0f, samples);
    auto box = std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f});
    auto hull = makeHullBox(0.4f, 0.3f, 0.4f);

    const WorldTransform meshTf = WorldTransform::identity();
    const WorldTransform hfTf{{-4.0, 0.0, -4.0}, Quat::identity()};

    {
        const auto r = dropOnto(mesh, meshTf, box, {{0.3, 1.5, 0.2}, Quat::identity()}, 120);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.position.y - 0.5) < 0.03);
        CHECK(r.lateSpeed < 0.05f);
    }
    {
        const auto r = dropOnto(mesh, meshTf, hull, {{-0.6, 1.5, 0.7}, Quat::identity()}, 120);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.position.y - 0.3) < 0.03);
        CHECK(r.lateSpeed < 0.05f);
    }
    {
        const auto r = dropOnto(hf, hfTf, box, {{0.3, 1.5, 0.2}, Quat::identity()}, 120);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.position.y - 0.75) < 0.03);
        CHECK(r.lateSpeed < 0.05f);
    }
    {
        const auto r = dropOnto(hf, hfTf, hull, {{-0.6, 1.5, 0.7}, Quat::identity()}, 120);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.position.y - 0.55) < 0.03);
        CHECK(r.lateSpeed < 0.05f);
    }
    {
        // Rotated box landing on an edge, cylinder and capsule (general GJK/EPA + capsule-triangle paths).
        const auto r = dropOnto(mesh, meshTf, box, {{0.1, 2.0, -0.3}, Quat::fromEulerXYZ(0.5f, 0.3f, 0.2f)}, 180);
        CHECK(r.finite);
        CHECK(std::fabs(r.pose.position.y - 0.5) < 0.03);
        const auto rc = dropOnto(mesh, meshTf, std::make_shared<CylinderShape>(0.3f, 0.4f), {{0.2, 1.5, 0.1}, Quat::identity()}, 120);
        CHECK(rc.finite);
        CHECK(std::fabs(rc.pose.position.y - 0.4) < 0.03);
        const auto rk = dropOnto(hf, hfTf, std::make_shared<CapsuleShape>(0.2f, 0.4f),
                                 {{0.2, 1.5, 0.1}, Quat::fromAxisAngle({0.0f, 0.0f, 1.0f}, 1.5707963f)}, 150);
        CHECK(rk.finite);
        CHECK(std::fabs(rk.pose.position.y - 0.45) < 0.03);
    }

    // Box resting flat across 4 coplanar triangles: one merged 4-point manifold, normal straight down.
    {
        std::vector<ContactManifold> ms;
        collideShapes(*box, {{0.0f, 0.49f, 0.0f}, Quat::identity()}, *mesh, Transform::identity(), 0.02f, ms);
        CHECK(ms.size() == 1);
        if (!ms.empty()) {
            CHECK(ms[0].pointCount == 4);
            CHECK(ms[0].normal.y < -0.999f);
            for (uint8_t i = 0; i < ms[0].pointCount; ++i) {
                CHECK(std::fabs(ms[0].points[i].separation + 0.01f) < 1e-3f);
            }
        }
    }
}

// --------------------------------------------------------------------------------------------------------
// 2. Box resting on a hull: the clipped face polygon replaces the EPA point => 4 corner contacts, no
//    interior point (was 3 corners + centre, flickering).
// --------------------------------------------------------------------------------------------------------
void testBoxOnHullFourPoints() {
    auto hull = makeHullBox(1.0f, 0.5f, 1.0f);
    BoxShape box(Vec3{0.5f, 0.5f, 0.5f});
    for (int k = 0; k < 8; ++k) {
        const float pen = 0.002f + 0.001f * static_cast<float>(k);
        const float yaw = 0.05f * static_cast<float>(k);
        std::vector<ContactManifold> ms;
        collideShapes(*hull, Transform::identity(), box,
                      {{0.05f * static_cast<float>(k % 3), 1.0f - pen, 0.0f}, Quat::fromAxisAngle({0.0f, 1.0f, 0.0f}, yaw)},
                      0.02f, ms);
        CHECK(ms.size() == 1);
        if (ms.empty()) continue;
        const auto& m = ms[0];
        CHECK(m.pointCount == 4);
        CHECK(m.normal.y > 0.999f);
        std::set<uint32_t> ids;
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            ids.insert(m.points[i].featureId);
            // Every contact is a box corner: |x|,|z| ~ 0.5 in the box frame (no interior EPA point).
            const Vec3 local = m.points[i].localPointB;
            CHECK(std::fabs(std::fabs(local.x) - 0.5f) < 1e-3f);
            CHECK(std::fabs(std::fabs(local.z) - 0.5f) < 1e-3f);
            CHECK(std::fabs(m.points[i].separation + pen) < 1e-3f);
        }
        CHECK(ids.size() == m.pointCount);
    }
    // Speculative (separated) resting configuration also yields the full face patch.
    std::vector<ContactManifold> ms;
    collideShapes(*hull, Transform::identity(), box, {{0.0f, 1.005f, 0.0f}, Quat::identity()}, 0.02f, ms);
    CHECK(ms.size() == 1 && ms[0].pointCount == 4);
    if (!ms.empty()) CHECK(std::fabs(ms[0].points[0].separation - 0.005f) < 1e-4f);
}

// --------------------------------------------------------------------------------------------------------
// 3. Compound chair: unique feature ids across children and lever arms in the BODY frame.
// --------------------------------------------------------------------------------------------------------
std::shared_ptr<CompoundShape> makeChair() {
    std::vector<SubShape> parts;
    auto leg = std::make_shared<BoxShape>(Vec3{0.05f, 0.25f, 0.05f});
    const float lx[4] = {-0.25f, 0.25f, -0.25f, 0.25f};
    const float lz[4] = {-0.25f, -0.25f, 0.25f, 0.25f};
    for (int i = 0; i < 4; ++i) {
        SubShape s;
        s.shape = leg;
        s.localTransform.position = {lx[i], -0.25f, lz[i]};
        parts.push_back(s);
    }
    SubShape seat;
    seat.shape = std::make_shared<BoxShape>(Vec3{0.32f, 0.04f, 0.32f});
    seat.localTransform.position = {0.0f, 0.04f, 0.0f};
    parts.push_back(seat);
    return std::make_shared<CompoundShape>(std::move(parts));
}

void testCompoundChair() {
    auto chair = makeChair();
    auto floor = std::make_shared<BoxShape>(Vec3{10.0f, 0.5f, 10.0f});

    // Narrow phase: chair standing on the floor, rotated about Y so lever-arm errors would show.
    const Transform tfChair{{0.0f, 0.5f - 0.003f, 0.0f}, Quat::fromAxisAngle({0.0f, 1.0f, 0.0f}, 0.7f)};
    const Transform tfFloor{{0.0f, -0.5f, 0.0f}, Quat::identity()};
    std::vector<ContactManifold> ms;
    collideShapes(*chair, tfChair, *floor, tfFloor, 0.02f, ms);
    CHECK(ms.size() == 4);
    std::set<uint32_t> ids;
    size_t total = 0;
    for (const auto& m : ms) {
        CHECK(m.pointCount == 4);
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            ids.insert(m.points[i].featureId);
            ++total;
            // localPointA must be expressed in the chair BODY frame (solver rotates it by the body rotation).
            const Vec3 back = tfChair.transformPoint(m.points[i].localPointA);
            CHECK((back - m.points[i].worldPointA).length() < 1e-4f);
            const Vec3 backB = tfFloor.transformPoint(m.points[i].localPointB);
            CHECK((backB - m.points[i].worldPointB).length() < 1e-4f);
        }
    }
    CHECK(ids.size() == total);

    // Floor as A (compound on side B): same guarantees.
    ms.clear();
    collideShapes(*floor, tfFloor, *chair, tfChair, 0.02f, ms);
    CHECK(ms.size() == 4);
    ids.clear();
    total = 0;
    for (const auto& m : ms) {
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            ids.insert(m.points[i].featureId);
            ++total;
            CHECK((tfChair.transformPoint(m.points[i].localPointB) - m.points[i].worldPointB).length() < 1e-4f);
        }
    }
    CHECK(ids.size() == total);

    // Dynamics: the chair dropped on the floor stands still and upright.
    const auto r = dropOnto(floor, {{0.0, -0.5, 0.0}, Quat::identity()}, chair,
                            {{0.0, 0.8, 0.0}, Quat::fromAxisAngle({0.0f, 1.0f, 0.0f}, 0.7f)}, 180);
    CHECK(r.finite);
    CHECK(std::fabs(r.pose.position.y - 0.5) < 0.03);
    CHECK(r.pose.rotation.rotate(Vec3::unitY()).y > 0.999f);
    CHECK(r.lateSpeed < 0.05f);
}

// --------------------------------------------------------------------------------------------------------
// 4. Tangent contact: GJK ends on the boundary (origin on the Minkowski surface); EPA must still return the
//    outward normal (A -> B), never an inverted one.
// --------------------------------------------------------------------------------------------------------
void testTangentEpaNormal() {
    auto hullA = makeHullBox(0.5f, 0.5f, 0.5f);
    auto hullB = makeHullBox(0.5f, 0.5f, 0.5f);
    const Vec3 dirs[6] = {{0, 1, 0}, {0, -1, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}};
    for (const Vec3& d : dirs) {
        for (int k = 0; k < 3; ++k) {
            const Vec3 lateral = (math::abs(d.y) > 0.5f) ? Vec3{0.1f * static_cast<float>(k), 0.0f, -0.07f * static_cast<float>(k)}
                                                         : Vec3{0.0f, 0.13f * static_cast<float>(k), 0.0f};
            const Transform tfA = Transform::identity();
            const Transform tfB{d * 1.0f + lateral, Quat::identity()}; // exactly touching
            const GjkConvex a = GjkConvex::fromShapeFull(*hullA, tfA);
            const GjkConvex b = GjkConvex::fromShapeFull(*hullB, tfB);
            const GjkResult g = gjkDistance(a, b);
            CHECK(g.intersecting || g.coreDistance < 1e-4f);
            if (g.intersecting) {
                EpaResult e{};
                CHECK(epaPenetration(a, b, g, e));
                CHECK(e.normal.dot(d) > 0.99f);
                CHECK(e.depth < 1e-3f);
            }
            std::vector<ContactManifold> ms;
            collideShapes(*hullA, tfA, *hullB, tfB, 0.01f, ms);
            CHECK(ms.size() == 1);
            if (!ms.empty()) {
                CHECK(ms[0].normal.dot(d) > 0.99f);
                CHECK(ms[0].pointCount == 4);
            }
        }
    }
    // Sphere core exactly touching a hull face from below.
    SphereShape s(0.25f);
    std::vector<ContactManifold> ms;
    collideShapes(*hullA, Transform::identity(), s, {{0.1f, -0.75f, 0.2f}, Quat::identity()}, 0.01f, ms);
    CHECK(ms.size() == 1 && ms[0].normal.y < -0.99f);
}

// --------------------------------------------------------------------------------------------------------
// 5. Speculative gap: exact GJK distance, normal and witness points (was a lower bound from the first
//    separating direction).
// --------------------------------------------------------------------------------------------------------
void testSpeculativeGapAccuracy() {
    auto hull = makeHullBox(0.5f, 0.5f, 0.5f);
    // Corner of B (rotated 45 deg about Z and X) above the top face of A.
    const Quat rot = Quat::fromAxisAngle(Vec3{1.0f, 0.0f, 1.0f}.normalized(), 0.6154797f); // vertex down
    const Vec3 lowest = rot.rotate(Vec3{0.0f, 0.0f, 0.0f});
    (void)lowest;
    // Measure B's lowest point along -Y from its support.
    const Vec3 sup = rot.rotate(hull->support(rot.rotateInv(Vec3{0.0f, -1.0f, 0.0f})));
    const float gap = 0.037f;
    const Transform tfB{{0.1f, 0.5f - sup.y + gap, -0.05f}, rot};
    std::vector<ContactManifold> ms;
    collideShapes(*hull, Transform::identity(), *hull, tfB, 0.1f, ms);
    CHECK(ms.size() == 1);
    if (!ms.empty()) {
        float minSep = 1e9f;
        for (uint8_t i = 0; i < ms[0].pointCount; ++i) minSep = math::min(minSep, ms[0].points[i].separation);
        CHECK(std::fabs(minSep - gap) < 2e-4f);
        CHECK(ms[0].normal.y > 0.999f);
    }

    // Edge-edge diagonal gap with a known analytic answer: two boxes offset diagonally in XZ.
    const GjkConvex a = GjkConvex::fromShapeFull(*hull, Transform::identity());
    const GjkConvex b = GjkConvex::fromShapeFull(*hull, {{1.3f, 1.2f, 0.0f}, Quat::identity()});
    const GjkResult g = gjkDistance(a, b);
    CHECK(!g.intersecting);
    const float expected = std::sqrt(0.3f * 0.3f + 0.2f * 0.2f);
    CHECK(std::fabs(g.coreDistance - expected) < 1e-4f);
    CHECK((g.coreB - g.coreA).length() - expected < 1e-4f);
    CHECK(std::fabs(g.coreA.x - 0.5f) < 1e-4f && std::fabs(g.coreA.y - 0.5f) < 1e-4f);
    CHECK(g.normal.dot(Vec3{0.3f, 0.2f, 0.0f}.normalized()) > 0.9999f);

    // Capsule core vs box: exact gap through the core proxy, and a near-tangent pair converges.
    CapsuleShape cap(0.2f, 0.5f);
    BoxShape box(Vec3{0.5f, 0.5f, 0.5f});
    ms.clear();
    collideShapes(box, Transform::identity(), cap,
                  {{0.0f, 0.5f + 0.2f + 0.05f, 0.0f}, Quat::fromAxisAngle({0.0f, 0.0f, 1.0f}, 1.5707963f)}, 0.1f, ms);
    CHECK(ms.size() == 1);
    if (!ms.empty()) {
        CHECK(ms[0].pointCount == 2); // lying flat: segment clipped against the box face
        for (uint8_t i = 0; i < ms[0].pointCount; ++i) CHECK(std::fabs(ms[0].points[i].separation - 0.05f) < 1e-4f);
    }
    const GjkConvex t1 = GjkConvex::fromShapeFull(box, Transform::identity());
    const GjkConvex t2 = GjkConvex::fromShapeFull(box, {{1.0f + 1e-4f, 0.999f, 0.0f}, Quat::fromAxisAngle({0.0f, 1.0f, 0.0f}, 1e-3f)});
    const GjkResult gt = gjkDistance(t1, t2);
    CHECK(gt.iterations < 64u);
}

// --------------------------------------------------------------------------------------------------------
// 6. Sphere vs triangle: when the normal is snapped to the face normal (inactive edge) the separation is the
//    plane distance minus the radius (was the feature distance => penetration underestimated).
// --------------------------------------------------------------------------------------------------------
void testSphereTriangleDepth() {
    cook::MeshInput quad;
    quad.vertices = {{-2.0f, 0.0f, -2.0f}, {2.0f, 0.0f, -2.0f}, {-2.0f, 0.0f, 2.0f}, {2.0f, 0.0f, 2.0f}};
    quad.indices = {0, 2, 1, 1, 2, 3}; // shared diagonal (2-1) is an inactive flat seam
    auto mesh = cook::cookTriangleMesh(quad).value;
    SphereShape sphere(0.5f);
    // Centre 0.4 above the plane, 0.15 off the diagonal: for one triangle the closest feature is the seam.
    const Vec3 onDiag{0.0f, 0.0f, 0.0f};
    const Vec3 off = Vec3{1.0f, 0.0f, 1.0f}.normalized() * 0.15f;
    const Transform tfS{onDiag + off + Vec3{0.0f, 0.4f, 0.0f}, Quat::identity()};
    std::vector<ContactManifold> ms;
    collideShapes(sphere, tfS, *mesh, Transform::identity(), 0.02f, ms);
    CHECK(!ms.empty());
    for (const auto& m : ms) {
        CHECK(m.normal.y < -0.999f);
        for (uint8_t i = 0; i < m.pointCount; ++i) {
            CHECK(std::fabs(m.points[i].separation + 0.1f) < 1e-4f);
        }
    }
}

// --------------------------------------------------------------------------------------------------------
// 7. Heightfield: "infinite" rays (FLT_MAX / +inf) hit, and the 2D DDA matches the brute-force reference.
// --------------------------------------------------------------------------------------------------------
void testHeightfieldRaycast() {
    constexpr uint32_t W = 33;
    constexpr uint32_t H = 29;
    std::vector<float> samples(W * H);
    for (uint32_t z = 0; z < H; ++z) {
        for (uint32_t x = 0; x < W; ++x) {
            samples[z * W + x] = 1.5f * math::detSin(0.37f * static_cast<float>(x)) * math::detCos(0.23f * static_cast<float>(z))
                + 0.05f * static_cast<float>((x * 7 + z * 13) % 5);
        }
    }
    HeightFieldShape hf(W, H, 0.75f, 1.25f, samples);

    // Infinite rays from far outside the bounds.
    const float infT[2] = {std::numeric_limits<float>::max(), std::numeric_limits<float>::infinity()};
    for (float maxT : infT) {
        LocalRayHit h{};
        CHECK(hf.raycastLocal({10.0f, 1.0e6f, 12.0f}, {0.0f, -1.0f, 0.0f}, maxT, h));
        LocalRayHit ref{};
        CHECK(hf.raycastBruteForceLocal({10.0f, 1.0e6f, 12.0f}, {0.0f, -1.0f, 0.0f}, maxT, ref));
        CHECK(std::fabs(h.t - ref.t) <= 1e-2f); // t ~ 1e6: float ulp is 0.06
        LocalRayHit h2{};
        const Vec3 d2 = Vec3{1.0f, -0.3f, 0.8f}.normalized();
        CHECK(hf.raycastLocal(Vec3{-200.0f, 60.0f, -160.0f}, d2, maxT, h2) == hf.raycastBruteForceLocal(Vec3{-200.0f, 60.0f, -160.0f}, d2, maxT, ref));
    }

    // DDA vs brute force over many rays (diagonal, axis-aligned, grazing, starting inside / outside).
    int compared = 0;
    for (int i = 0; i < 400; ++i) {
        const float fi = static_cast<float>(i);
        const Vec3 origin{
            -3.0f + 30.0f * (0.5f + 0.5f * math::detSin(fi * 1.7f)),
            4.0f + 2.0f * math::detCos(fi * 0.9f),
            -3.0f + 38.0f * (0.5f + 0.5f * math::detCos(fi * 1.3f)),
        };
        Vec3 dir{math::detSin(fi * 2.3f), -0.15f - 0.85f * (0.5f + 0.5f * math::detSin(fi * 0.7f)), math::detCos(fi * 3.1f)};
        if (i % 10 == 0) dir = {1.0f, -0.05f, 0.0f};
        if (i % 10 == 1) dir = {0.0f, -0.05f, -1.0f};
        if (i % 10 == 2) dir = {0.0f, -1.0f, 0.0f};
        dir = dir.normalized();
        const float maxT = (i % 3 == 0) ? std::numeric_limits<float>::max() : 80.0f;
        LocalRayHit a{}, b{};
        const bool ha = hf.raycastLocal(origin, dir, maxT, a);
        const bool hb = hf.raycastBruteForceLocal(origin, dir, maxT, b);
        CHECK(ha == hb);
        if (ha && hb) {
            CHECK(std::fabs(a.t - b.t) < 1e-4f);
            CHECK(a.subIndex == b.subIndex || std::fabs(a.t - b.t) < 1e-5f);
            ++compared;
        }
    }
    if (compared <= 100) std::cerr << "heightfield DDA compared hits: " << compared << "\n";
    CHECK(compared > 100);

    // Query box far outside / huge never hits float->int UB and enumerates the clamped range only.
    uint32_t count = 0;
    hf.queryAabbLocal({{-1e30f, -1e30f, -1e30f}, {1e30f, 1e30f, 1e30f}},
                      [&](const Vec3&, const Vec3&, const Vec3&, uint32_t) { ++count; });
    CHECK(count == (W - 1) * (H - 1) * 2);

    // Active edges: flat terrain => interior seams inactive, borders active; a sharp ridge stays active.
    HeightFieldShape flat(4, 4, 1.0f, 1.0f, std::vector<float>(16, 0.0f));
    const HeightFieldTriangle t00 = flat.cellTriangle(0, 0, 0);
    CHECK((t00.activeEdges & 0x1u) != 0); // left border
    CHECK((t00.activeEdges & 0x4u) != 0); // bottom border
    CHECK((t00.activeEdges & 0x2u) == 0); // flat diagonal
    const HeightFieldTriangle t11 = flat.cellTriangle(1, 1, 1);
    CHECK(t11.activeEdges == 0u);
    std::vector<float> ridge(16, 0.0f);
    for (uint32_t z = 0; z < 4; ++z) ridge[z * 4 + 1] = 1.0f; // ridge along x = 1
    HeightFieldShape ridged(4, 4, 1.0f, 1.0f, ridge);
    CHECK((ridged.cellTriangle(1, 1, 0).activeEdges & 0x1u) != 0); // left edge of cell 1 sits on the ridge
}

// --------------------------------------------------------------------------------------------------------
// 8. Long shape cast vs a thin wall: no tunnelling, exact TOI and the wall normal (not a probe ray normal).
// --------------------------------------------------------------------------------------------------------
void testLongShapeCast() {
    SceneQueries scene;
    auto wall = std::make_shared<BoxShape>(Vec3{0.005f, 5.0f, 5.0f});
    QueryBodyEntry e{};
    e.bodyId = BodyId{1, 1};
    e.transform = {{500.0, 0.0, 0.0}, Quat::identity()};
    e.layer = BroadPhaseLayer::Static;
    e.filter = {CollisionChannel::WorldStatic, kAllChannelsMask, 0};
    e.simpleShape = wall;
    {
        auto lock = scene.lockForWrite();
        scene.upsertBody(e);
    }
    QueryFilter qf{};
    qf.filter = {CollisionChannel::WorldDynamic, kAllChannelsMask, 0};

    SphereShape sphere(0.1f);
    ShapeCastHit hit{};
    CHECK(scene.shapeCast(sphere, {{0.0, 0.3, 0.2}, Quat::identity()}, {1.0f, 0.0f, 0.0f}, 1000.0f, qf, hit));
    CHECK(hit.bodyId == e.bodyId);
    CHECK(std::fabs(hit.fraction * 1000.0f - (500.0f - 0.005f - 0.1f)) < 0.01f);
    CHECK(hit.normal.x < -0.999f);
    CHECK(std::fabs(static_cast<float>(hit.position.x) - 499.995f) < 0.01f);

    // Box hitting the wall's vertical edge obliquely: the GJK witness normal at TOI, not a centre ray.
    BoxShape cube(Vec3{0.25f, 0.25f, 0.25f});
    const Vec3 dir = Vec3{1.0f, 0.0f, 0.4f}.normalized();
    ShapeCastHit hb{};
    CHECK(scene.shapeCast(cube, {{0.0, 0.0, -205.0}, Quat::identity()}, dir, 1000.0f, qf, hb));
    if (hb.bodyId == e.bodyId) {
        CHECK(hb.normal.dot(dir) < 0.0f);
        CHECK(std::fabs(hb.normal.length() - 1.0f) < 1e-4f);
    }

    // Wall behind the start is never reported; overlapping response and trigger shapes do not block.
    ShapeCastHit back{};
    CHECK(!scene.shapeCast(sphere, {{0.0, 0.0, 0.0}, Quat::identity()}, {-1.0f, 0.0f, 0.0f}, 1000.0f, qf, back));
    QueryFilter overlapOnly = qf;
    overlapOnly.filter = {CollisionChannel::WorldDynamic, kNoChannelsMask, kAllChannelsMask};
    ShapeCastHit ov{};
    CHECK(!scene.shapeCast(sphere, {{0.0, 0.3, 0.2}, Quat::identity()}, {1.0f, 0.0f, 0.0f}, 1000.0f, overlapOnly, ov));

    // Mesh target: sweep straight down onto a mesh floor far below.
    auto mesh = cook::cookTriangleMesh(makeFlatGrid(4, 2.0f, 0.0f, -4.0f)).value;
    QueryBodyEntry me{};
    me.bodyId = BodyId{2, 1};
    me.transform = {{0.0, -300.0, 0.0}, Quat::identity()};
    me.layer = BroadPhaseLayer::Static;
    me.filter = e.filter;
    me.simpleShape = mesh;
    {
        auto lock = scene.lockForWrite();
        scene.upsertBody(me);
    }
    ShapeCastHit mh{};
    CHECK(scene.shapeCast(sphere, {{0.3, 0.0, 0.7}, Quat::identity()}, {0.0f, -1.0f, 0.0f}, 400.0f, qf, mh));
    CHECK(mh.bodyId == me.bodyId);
    CHECK(std::fabs(mh.fraction * 400.0f - 299.9f) < 0.01f);
    CHECK(mh.normal.y > 0.999f);
}

// --------------------------------------------------------------------------------------------------------
// 9. BVH: a tree deeper than the traversal stack is detected at construction and served by the exact
//    brute-force path (never silently dropping subtrees); a valid deep chain is traversed fully.
// --------------------------------------------------------------------------------------------------------
std::shared_ptr<TriangleMeshShape> makeChainMesh(uint32_t depth) {
    std::vector<Vec3> verts;
    std::vector<MeshTriangle> tris;
    for (uint32_t i = 0; i <= depth; ++i) {
        const float x = static_cast<float>(i);
        const uint32_t b = static_cast<uint32_t>(verts.size());
        verts.push_back({x, 0.0f, 0.0f});
        verts.push_back({x, 0.0f, 1.0f});
        verts.push_back({x + 0.9f, 0.0f, 0.0f});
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
    Aabb3f bounds = Aabb3f::empty();
    for (const auto& v : verts) bounds.expand(v);
    auto mesh = std::make_shared<TriangleMeshShape>(verts, tris, std::vector<Vec2>{}, nodes, std::vector<Bvh4Node>{}, bounds);
    (void)mesh->refitVertices(verts); // computes the node bounds for usable trees
    return mesh;
}

void testDeepBvh() {
    for (uint32_t depth : {20u, 30u, 60u, 200u}) {
        auto mesh = makeChainMesh(depth);
        const bool expectUsable = (depth * 7u + 1u) <= static_cast<uint32_t>(TriangleMeshShape::kTraversalStackSize);
        CHECK(mesh->bvh8Usable() == expectUsable);
        uint32_t found = 0;
        mesh->queryAabbLocal(mesh->localBounds().expanded(0.1f), [&](uint32_t) { ++found; });
        CHECK(found == depth + 1);
        // The deepest triangle is still reachable by a ray.
        LocalRayHit h{}, ref{};
        const Vec3 o{static_cast<float>(depth) + 0.2f, 1.0f, 0.2f};
        CHECK(mesh->raycastLocal(o, {0.0f, -1.0f, 0.0f}, 5.0f, h));
        CHECK(mesh->raycastBruteForceLocal(o, {0.0f, -1.0f, 0.0f}, 5.0f, ref));
        CHECK(h.subIndex == ref.subIndex && h.subIndex == depth);
    }
    // Cooked meshes are validated as usable; SIMD overlap traversal returns identical sets on all backends.
    auto grid = cook::cookTriangleMesh(makeFlatGrid(24, 0.5f, 0.0f, -6.0f)).value;
    CHECK(grid->bvh8Usable() && grid->bvh4Usable());
    const Aabb3f q{{-1.3f, -0.5f, 0.2f}, {2.1f, 0.5f, 3.3f}};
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
    quad.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}, {1, 0, 1}};
    quad.indices = {0, 2, 1, 1, 2, 3};
    auto qm = cook::cookTriangleMesh(quad).value;
    bool anyInactive = false;
    for (const auto& t : qm->triangles()) anyInactive |= (t.activeEdges != 0x7u);
    CHECK(anyInactive);
    std::vector<Vec3> folded = qm->vertices();
    for (auto& v : folded) {
        if (v.x + v.z > 1.5f || v.x + v.z < 0.5f) v.y = -0.5f; // far corners drop: shared diagonal is a ridge
    }
    CHECK(qm->refitVertices(folded));
    for (const auto& t : qm->triangles()) CHECK(t.activeEdges == 0x7u);
}

// --------------------------------------------------------------------------------------------------------
// 10. Concurrency: raycasts from several threads while a writer mutates the scene under lockForWrite().
// --------------------------------------------------------------------------------------------------------
void testConcurrentQueries() {
    SceneQueries scene;
    auto box = std::make_shared<BoxShape>(Vec3{0.5f, 0.5f, 0.5f});
    QueryBodyEntry ground{};
    ground.bodyId = BodyId{0, 1};
    ground.layer = BroadPhaseLayer::Static;
    ground.simpleShape = std::make_shared<BoxShape>(Vec3{50.0f, 0.5f, 50.0f});
    ground.transform = {{0.0, -0.5, 0.0}, Quat::identity()};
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
            e.transform = {{static_cast<double>(i % 40), 10.0 + static_cast<double>(i % 7), 0.0}, Quat::identity()};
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
                if (!scene.raycast({20.0 + r, 50.0, 30.0}, {0.0f, -1.0f, 0.0f}, 100.0f, qf, h)) {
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
        const Vec3d c{static_cast<double>(i) * 0.5, 0.0, 0.0};
        bp.insert(BroadPhaseLayer::Dynamic, BodyId{i, 1}, Aabb3d::fromCenterExtents(c, {0.4, 0.4, 0.4}));
    }
    bp.insert(BroadPhaseLayer::Static, BodyId{100, 1}, Aabb3d::fromCenterExtents({0.0, -1.0, 0.0}, {100.0, 0.7, 1.0}));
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
    auto mesh = cook::cookTriangleMesh(makeFlatGrid(6, 0.5f, 0.0f, -1.5f)).value;
    auto hull = makeHullBox(0.6f, 0.3f, 0.45f);
    const Transform tf{{0.1f, 0.29f, 0.05f}, Quat::fromEulerXYZ(0.08f, 0.4f, 0.05f)};
    std::vector<ContactManifold> a, b;
    collideShapes(*hull, tf, *mesh, Transform::identity(), 0.02f, a);
    collideShapes(*hull, tf, *mesh, Transform::identity(), 0.02f, b);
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
// 13. Small hulls keep their real volume / mass (no absolute 1e-6 m^3 floor); strided refit.
// --------------------------------------------------------------------------------------------------------
void testSmallHullMassAndStridedRefit() {
    auto tiny = makeHullBox(0.002f, 0.002f, 0.002f); // 4 mm cube: 6.4e-8 m^3
    CHECK(tiny != nullptr);
    if (tiny) {
        CHECK(std::fabs(tiny->volume() - 6.4e-8f) < 1e-9f);
        const MassProperties mp = tiny->computeMassProperties(1000.0f);
        CHECK(std::fabs(mp.mass - 6.4e-5f) < 1e-6f);
        CHECK(mp.inertia.matrix.c0.x > 0.0f);
    }
    auto big = makeHullBox(1.0f, 2.0f, 3.0f);
    CHECK(std::fabs(big->volume() - 48.0f) < 1e-3f);

    // Strided refit (interleaved position + extra payload) equals the packed refit.
    struct Particle {
        Vec3 pos;
        float mass;
        Vec3 vel;
    };
    auto a = cook::cookTriangleMesh(makeFlatGrid(3, 1.0f, 0.0f, 0.0f)).value;
    auto b = cook::cookTriangleMesh(makeFlatGrid(3, 1.0f, 0.0f, 0.0f)).value;
    std::vector<Vec3> packed = a->vertices();
    std::vector<Particle> inter(packed.size());
    for (size_t i = 0; i < packed.size(); ++i) {
        packed[i].y = 0.1f * static_cast<float>(i % 3);
        inter[i] = Particle{packed[i], 1.0f, Vec3::zero()};
    }
    CHECK(a->refitVertices(packed));
    CHECK(b->refitVertices(&inter[0].pos, inter.size(), sizeof(Particle)));
    bool same = true;
    for (size_t i = 0; i < packed.size(); ++i) same &= (a->vertices()[i].y == b->vertices()[i].y);
    CHECK(same);
    CHECK(!b->refitVertices(&inter[0].pos, inter.size(), 4)); // stride smaller than a Vec3 is rejected
}

} // namespace

int main() {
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
    testConcurrentQueries();
    testBroadPhase();
    testMeshFeatureIds();

    if (gFailures == 0) {
        std::cout << "[PASS] AuditCollisionRegression\n";
        return 0;
    }
    return 1;
}
