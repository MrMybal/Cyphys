#include "Scenes.h"

#include "MathUtil.h"

#include <algorithm>
#include <cmath>

namespace cmp {
namespace {

constexpr double kPi = 3.14159265358979323846;

uint32_t addShape(Scene& s, ShapeDesc shape) {
    s.shapes.push_back(std::move(shape));
    return static_cast<uint32_t>(s.shapes.size() - 1);
}

ShapeDesc box(float hx, float hy, float hz) {
    ShapeDesc d;
    d.kind = ShapeKind::Box;
    d.halfExtents = {hx, hy, hz};
    return d;
}

ShapeDesc sphere(float r) {
    ShapeDesc d;
    d.kind = ShapeKind::Sphere;
    d.radius = r;
    return d;
}

ShapeDesc capsule(float r, float halfHeight) {
    ShapeDesc d;
    d.kind = ShapeKind::Capsule;
    d.radius = r;
    d.halfHeight = halfHeight;
    return d;
}

/// Static box whose top face is the plane z = 0, centred on (cx, cy).
void addGround(Scene& s, double halfSize, double cx = 0.0, double cy = 0.0) {
    const auto shape = addShape(s, box(static_cast<float>(halfSize), static_cast<float>(halfSize), 50.0f));
    BodyDesc b;
    b.shape = shape;
    b.motion = Motion::Static;
    b.position = {cx, cy, -50.0};
    s.bodies.push_back(b);
    s.checks.flatGround = true;
    s.checks.groundZ = 0.0;
}

int scaled(int count, const SceneParams& p) {
    return std::max(1, static_cast<int>(std::lround(count * p.scale)));
}

void finish(Scene& s, const SceneParams& p, int defaultFrames) {
    s.frames = p.frames > 0 ? p.frames : defaultFrames;
}

void keepAwake(Scene& s) {
    for (auto& b : s.bodies) b.allowSleep = false;
}

// ---------------------------------------------------------------------------------------------
// pile: boxes, spheres and capsules dropped as a block on a flat ground.
// ---------------------------------------------------------------------------------------------
Scene makePile(const SceneParams& p, int baseCount, const char* name) {
    Scene s;
    s.name = name;
    const int count = scaled(baseCount, p);
    s.description = "Mixed boxes, spheres and capsules (" + std::to_string(count) +
                    ") dropped as a block on a flat ground";
    const int side = std::max(1, static_cast<int>(std::ceil(std::sqrt(count / 8.0))));
    const double spacing = 100.0; // > the bounding diameter of every shape plus the jitter
    addGround(s, std::max(3000.0, side * spacing * 3.0));
    const uint32_t shapes[3] = {
        addShape(s, box(25.0f, 25.0f, 25.0f)),
        addShape(s, sphere(25.0f)),
        addShape(s, capsule(15.0f, 20.0f)),
    };
    Rng rng(0xC0FFEE01u);
    for (int i = 0; i < count; ++i) {
        const int layer = i / (side * side);
        const int ix = (i % (side * side)) / side;
        const int iy = i % side;
        BodyDesc b;
        b.shape = shapes[i % 3];
        b.position = {(ix - 0.5 * (side - 1)) * spacing + rng.uniform(-5.0, 5.0),
                      (iy - 0.5 * (side - 1)) * spacing + rng.uniform(-5.0, 5.0),
                      100.0 + layer * spacing};
        const Vec3d axis{rng.uniform(-1.0, 1.0), rng.uniform(-1.0, 1.0), rng.uniform(0.1, 1.0)};
        b.rotation = toQf(qaxisAngle(axis, rng.uniform(-kPi, kPi)));
        s.bodies.push_back(b);
    }
    s.checks.settles = true;
    finish(s, p, 600);
    return s;
}

// ---------------------------------------------------------------------------------------------
// pyramids: square pyramids of 1 m boxes (k x k boxes on layer k from the top).
// ---------------------------------------------------------------------------------------------
int addPyramid(Scene& s, uint32_t boxShape, int height, double cx, double cy) {
    const double size = 100.0;
    const double gap = 0.5; // horizontal gap: neighbours start just apart
    int top = -1;
    for (int layer = 0; layer < height; ++layer) {
        const int n = height - layer;
        for (int ix = 0; ix < n; ++ix) {
            for (int iy = 0; iy < n; ++iy) {
                BodyDesc b;
                b.shape = boxShape;
                b.position = {cx + (ix - 0.5 * (n - 1)) * (size + gap), cy + (iy - 0.5 * (n - 1)) * (size + gap),
                              50.0 + layer * size};
                s.bodies.push_back(b);
                top = static_cast<int>(s.bodies.size() - 1);
            }
        }
    }
    return top;
}

Scene makePyramid(const SceneParams& p) {
    Scene s;
    s.name = "pyramid";
    const int height = 16;
    s.description = "Square pyramid of 1496 boxes of 1 m (height 16): stacking stability";
    addGround(s, 5000.0);
    const auto cube = addShape(s, box(50.0f, 50.0f, 50.0f));
    s.checks.trackedBody = addPyramid(s, cube, height, 0.0, 0.0);
    s.checks.displacedThreshold = 25.0;
    s.checks.settles = true;
    keepAwake(s);
    finish(s, p, 600);
    return s;
}

Scene makeFarPyramid(const SceneParams& p) {
    Scene s;
    s.name = "far_pyramid";
    const int height = 10;
    s.description = "Pyramid of 385 boxes (height 10) at " + std::to_string(static_cast<long long>(p.farOffset)) +
                    " cm from the origin on X and Y: large-world precision";
    const double o = p.farOffset;
    addGround(s, 3000.0, o, o);
    const auto cube = addShape(s, box(50.0f, 50.0f, 50.0f));
    s.checks.trackedBody = addPyramid(s, cube, height, o, o);
    s.checks.displacedThreshold = 25.0;
    s.checks.settles = true;
    keepAwake(s);
    finish(s, p, 600);
    return s;
}

Scene makeManyPyramids(const SceneParams& p) {
    Scene s;
    s.name = "many_pyramids";
    const int grid = std::max(1, static_cast<int>(std::lround(6.0 * std::sqrt(p.scale))));
    const int height = 6;
    s.description = std::to_string(grid * grid) + " separate pyramids of 91 boxes: many independent islands";
    const double spacing = 1200.0;
    addGround(s, std::max(3000.0, grid * spacing));
    const auto cube = addShape(s, box(50.0f, 50.0f, 50.0f));
    for (int gx = 0; gx < grid; ++gx) {
        for (int gy = 0; gy < grid; ++gy) {
            (void)addPyramid(s, cube, height, (gx - 0.5 * (grid - 1)) * spacing, (gy - 0.5 * (grid - 1)) * spacing);
        }
    }
    s.checks.displacedThreshold = 25.0;
    s.checks.settles = true;
    keepAwake(s);
    finish(s, p, 600);
    return s;
}

// ---------------------------------------------------------------------------------------------
// joint_grid: a horizontal net of spheres linked by point joints, held by one edge: it falls and
// swings like a curtain (held by its four corners only, 235 t of spheres pull every engine apart).
// ---------------------------------------------------------------------------------------------
Scene makeJointGrid(const SceneParams& p) {
    Scene s;
    s.name = "joint_grid";
    const int n = std::max(4, static_cast<int>(std::lround(60.0 * std::sqrt(p.scale))));
    const double spacing = 100.0;
    s.description = "Net of " + std::to_string(n * n) + " spheres and " + std::to_string(2 * n * (n - 1)) +
                    " point joints held by one edge: joint solver";
    const auto ball = addShape(s, sphere(25.0f));
    const double z = 8000.0;
    auto index = [n](int i, int j) { return static_cast<uint32_t>(i * n + j); };
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            BodyDesc b;
            b.shape = ball;
            b.motion = i == 0 ? Motion::Static : Motion::Dynamic;
            b.position = {(i - 0.5 * (n - 1)) * spacing, (j - 0.5 * (n - 1)) * spacing, z};
            s.bodies.push_back(b);
        }
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            const int dirs[2][2] = {{1, 0}, {0, 1}};
            for (const auto& d : dirs) {
                const int i2 = i + d[0];
                const int j2 = j + d[1];
                if (i2 >= n || j2 >= n) continue;
                JointDesc jd;
                jd.kind = JointKind::Point;
                jd.bodyA = index(i, j);
                jd.bodyB = index(i2, j2);
                const auto& a = s.bodies[jd.bodyA].position;
                const auto& b = s.bodies[jd.bodyB].position;
                jd.anchor = mul(add(a, b), 0.5);
                s.joints.push_back(jd);
            }
        }
    }
    keepAwake(s);
    finish(s, p, 600);
    return s;
}

// ---------------------------------------------------------------------------------------------
// ragdolls: 11-body humanoids (boxes, spheres, capsules; cone-twist and hinge joints) in a pile.
// ---------------------------------------------------------------------------------------------
struct RagdollShapes {
    uint32_t pelvis, torso, head, arm, thigh, shin;
};

void addRagdoll(Scene& s, const RagdollShapes& sh, const Q& rot, const Vec3d& pos, uint32_t group) {
    const uint32_t first = static_cast<uint32_t>(s.bodies.size());
    // Layout standing on z = 0, facing +X, arms along +/-Y.
    const Q armRot = qaxisAngle({1.0, 0.0, 0.0}, -0.5 * kPi); // capsule local Z -> world +Y
    struct Part {
        uint32_t shape;
        Vec3d p;
        Q q;
    };
    const Part parts[11] = {
        {sh.pelvis, {0.0, 0.0, 100.0}, {}},    // 0 pelvis
        {sh.torso, {0.0, 0.0, 137.0}, {}},     // 1 torso
        {sh.head, {0.0, 0.0, 177.0}, {}},      // 2 head
        {sh.arm, {0.0, 40.0, 155.0}, armRot},  // 3 right upper arm
        {sh.arm, {0.0, 72.0, 155.0}, armRot},  // 4 right forearm
        {sh.arm, {0.0, -40.0, 155.0}, armRot}, // 5 left upper arm
        {sh.arm, {0.0, -72.0, 155.0}, armRot}, // 6 left forearm
        {sh.thigh, {0.0, 10.0, 66.0}, {}},     // 7 right thigh
        {sh.shin, {0.0, 10.0, 22.0}, {}},      // 8 right shin
        {sh.thigh, {0.0, -10.0, 66.0}, {}},    // 9 left thigh
        {sh.shin, {0.0, -10.0, 22.0}, {}},     // 10 left shin
    };
    for (const auto& part : parts) {
        BodyDesc b;
        b.shape = part.shape;
        b.position = add(pos, qrotate(rot, part.p));
        b.rotation = toQf(qnormalize(qmul(rot, part.q)));
        b.group = group;
        s.bodies.push_back(b);
    }
    auto joint = [&](JointKind kind, int a, int b, Vec3d anchor, Vec3d axis, Vec3d normal, double swing,
                     double twist) {
        JointDesc j;
        j.kind = kind;
        j.bodyA = first + static_cast<uint32_t>(a);
        j.bodyB = first + static_cast<uint32_t>(b);
        j.anchor = add(pos, qrotate(rot, anchor));
        j.axis = toF(qrotate(rot, axis));
        j.normal = toF(qrotate(rot, normal));
        if (kind == JointKind::Hinge) {
            j.limited = true;
            j.lower = static_cast<float>(-twist);
            j.upper = static_cast<float>(twist);
        } else {
            j.swing = static_cast<float>(swing);
            j.twistLower = static_cast<float>(-twist);
            j.twistUpper = static_cast<float>(twist);
        }
        s.joints.push_back(j);
    };
    const Vec3d X{1.0, 0.0, 0.0}, Y{0.0, 1.0, 0.0}, Z{0.0, 0.0, 1.0};
    joint(JointKind::ConeTwist, 0, 1, {0.0, 0.0, 112.0}, Z, X, 0.5, 0.4);    // spine
    joint(JointKind::ConeTwist, 1, 2, {0.0, 0.0, 163.0}, Z, X, 0.6, 0.6);    // neck
    joint(JointKind::ConeTwist, 1, 3, {0.0, 24.0, 155.0}, Y, X, 1.0, 0.5);   // right shoulder
    joint(JointKind::Hinge, 3, 4, {0.0, 56.0, 155.0}, Z, X, 0.0, 1.2);       // right elbow
    joint(JointKind::ConeTwist, 1, 5, {0.0, -24.0, 155.0}, Y, X, 1.0, 0.5);  // left shoulder
    joint(JointKind::Hinge, 5, 6, {0.0, -56.0, 155.0}, Z, X, 0.0, 1.2);      // left elbow
    joint(JointKind::ConeTwist, 0, 7, {0.0, 10.0, 88.0}, Z, X, 0.8, 0.3);    // right hip
    joint(JointKind::Hinge, 7, 8, {0.0, 10.0, 44.0}, Y, X, 0.0, 1.2);        // right knee
    joint(JointKind::ConeTwist, 0, 9, {0.0, -10.0, 88.0}, Z, X, 0.8, 0.3);   // left hip
    joint(JointKind::Hinge, 9, 10, {0.0, -10.0, 44.0}, Y, X, 0.0, 1.2);      // left knee
}

Scene makeRagdolls(const SceneParams& p) {
    Scene s;
    s.name = "ragdolls";
    const int count = scaled(128, p);
    s.description = std::to_string(count) + " ragdolls of 11 bodies and 10 joints falling in a pile";
    const int side = std::max(1, static_cast<int>(std::ceil(std::sqrt(count / 2.0))));
    const double spacing = 250.0;
    addGround(s, std::max(3000.0, side * spacing * 2.0));
    RagdollShapes sh{};
    sh.pelvis = addShape(s, box(15.0f, 20.0f, 12.0f));
    sh.torso = addShape(s, box(14.0f, 22.0f, 25.0f));
    sh.head = addShape(s, sphere(12.0f));
    sh.arm = addShape(s, capsule(6.0f, 10.0f));
    sh.thigh = addShape(s, capsule(8.0f, 14.0f));
    sh.shin = addShape(s, capsule(7.0f, 15.0f));
    Rng rng(0x5A6D011Fu);
    for (int i = 0; i < count; ++i) {
        const int layer = i / (side * side);
        const int ix = (i % (side * side)) / side;
        const int iy = i % side;
        const Q yaw = qaxisAngle({0.0, 0.0, 1.0}, rng.uniform(-kPi, kPi));
        const Q tilt = qaxisAngle({1.0, 0.0, 0.0}, rng.uniform(-0.4, 0.4));
        const Vec3d pos{(ix - 0.5 * (side - 1)) * spacing, (iy - 0.5 * (side - 1)) * spacing, 50.0 + layer * 260.0};
        addRagdoll(s, sh, qmul(yaw, tilt), pos, static_cast<uint32_t>(i + 1));
    }
    s.checks.settles = true;
    finish(s, p, 600);
    return s;
}

// ---------------------------------------------------------------------------------------------
// Terrain mesh (convex_vs_mesh, raycast).
// ---------------------------------------------------------------------------------------------
double terrainHeight(double x, double y) {
    return 120.0 * std::sin(x * 0.006) * std::cos(y * 0.005) + 40.0 * std::sin(x * 0.021 + y * 0.017);
}

/// Static terrain of cells x cells squares of `cell` cm centred on the origin.
void addTerrain(Scene& s, int cells, double cell) {
    ShapeDesc mesh;
    mesh.kind = ShapeKind::TriangleMesh;
    const double origin = -0.5 * cells * cell;
    auto& checks = s.checks;
    checks.terrain = true;
    checks.terrainOriginX = origin;
    checks.terrainOriginY = origin;
    checks.terrainCell = cell;
    checks.terrainCells = cells;
    checks.terrainHeights.clear();
    for (int ix = 0; ix <= cells; ++ix) {
        for (int iy = 0; iy <= cells; ++iy) {
            const double x = origin + ix * cell;
            const double y = origin + iy * cell;
            const float h = static_cast<float>(terrainHeight(x, y));
            mesh.vertices.push_back({static_cast<float>(x), static_cast<float>(y), h});
            checks.terrainHeights.push_back(h);
        }
    }
    for (int ix = 0; ix < cells; ++ix) {
        for (int iy = 0; iy < cells; ++iy) {
            const uint32_t i00 = static_cast<uint32_t>(ix * (cells + 1) + iy); // (x, y)
            const uint32_t i01 = i00 + 1;                                      // (x, y + 1)
            const uint32_t i10 = i00 + static_cast<uint32_t>(cells + 1);       // (x + 1, y)
            const uint32_t i11 = i10 + 1;
            // cross(+X, +Y) = +Z: front faces look up.
            mesh.indices.insert(mesh.indices.end(), {i00, i10, i01, i10, i11, i01});
        }
    }
    const auto shape = addShape(s, std::move(mesh));
    BodyDesc b;
    b.shape = shape;
    b.motion = Motion::Static;
    s.bodies.push_back(b);
}

ShapeDesc randomHull(Rng& rng, double radius, int points) {
    ShapeDesc d;
    d.kind = ShapeKind::ConvexHull;
    for (int i = 0; i < points; ++i) {
        // Points on a squashed, perturbed sphere.
        const double u = rng.uniform(-1.0, 1.0);
        const double a = rng.uniform(0.0, 2.0 * kPi);
        const double r = radius * rng.uniform(0.75, 1.0);
        const double c = std::sqrt(std::max(0.0, 1.0 - u * u));
        d.points.push_back({static_cast<float>(r * c * std::cos(a)), static_cast<float>(r * c * std::sin(a) * 0.8),
                            static_cast<float>(r * u * 0.7)});
    }
    return d;
}

Scene makeConvexVsMesh(const SceneParams& p) {
    Scene s;
    s.name = "convex_vs_mesh";
    const int count = scaled(2000, p);
    s.description = std::to_string(count) + " convex hulls (20 points) falling on a 20,000-triangle terrain";
    addTerrain(s, 100, 100.0);
    Rng rng(0x7E77A1Au);
    uint32_t hulls[4];
    for (auto& h : hulls) h = addShape(s, randomHull(rng, 30.0, 20));
    const int side = std::max(1, static_cast<int>(std::ceil(std::sqrt(count / 4.0))));
    const double spacing = 90.0;
    for (int i = 0; i < count; ++i) {
        const int layer = i / (side * side);
        const int ix = (i % (side * side)) / side;
        const int iy = i % side;
        BodyDesc b;
        b.shape = hulls[i % 4];
        const double x = (ix - 0.5 * (side - 1)) * spacing * 2.0;
        const double y = (iy - 0.5 * (side - 1)) * spacing * 2.0;
        b.position = {x, y, 250.0 + layer * spacing};
        b.rotation = toQf(qaxisAngle({rng.uniform(-1.0, 1.0), rng.uniform(-1.0, 1.0), 1.0}, rng.uniform(-kPi, kPi)));
        s.bodies.push_back(b);
    }
    s.checks.settles = true;
    finish(s, p, 600);
    return s;
}

// ---------------------------------------------------------------------------------------------
// raycast: static terrain and boxes, 100,000 rays (down and horizontal).
// ---------------------------------------------------------------------------------------------
Scene makeRaycast(const SceneParams& p) {
    Scene s;
    s.name = "raycast";
    const int rays = scaled(100000, p);
    s.description = std::to_string(rays) + " rays against a 32,768-triangle terrain and 1,000 static boxes";
    const int cells = 128;
    const double cell = 100.0;
    addTerrain(s, cells, cell);
    const double half = 0.5 * cells * cell;
    Rng rng(0x2A1CA57u);
    const size_t firstBox = s.bodies.size() + 0;
    const auto shapeA = addShape(s, box(50.0f, 50.0f, 100.0f));
    const auto shapeB = addShape(s, box(150.0f, 40.0f, 60.0f));
    for (int i = 0; i < 1000; ++i) {
        BodyDesc b;
        b.shape = (i % 3 == 0) ? shapeB : shapeA;
        b.motion = Motion::Static;
        const double x = rng.uniform(-half + 300.0, half - 300.0);
        const double y = rng.uniform(-half + 300.0, half - 300.0);
        b.position = {x, y, terrainHeight(x, y) + 40.0};
        b.rotation = toQf(qaxisAngle({0.0, 0.0, 1.0}, rng.uniform(-kPi, kPi)));
        s.bodies.push_back(b);
    }
    for (int i = 0; i < rays; ++i) {
        RayDesc r;
        if (i % 4 != 3) {
            r.origin = {rng.uniform(-half, half), rng.uniform(-half, half), 1500.0};
            const Vec3d d{rng.uniform(-0.2, 0.2), rng.uniform(-0.2, 0.2), -1.0};
            r.direction = toF(mul(d, 1.0 / length(d)));
            r.maxDistance = 3000.0f;
        } else {
            // Above the terrain and away from every box, so no ray starts inside a shape (engines
            // answer that case differently).
            double x = 0.0, y = 0.0;
            bool clear = false;
            while (!clear) {
                x = rng.uniform(-half * 0.8, half * 0.8);
                y = rng.uniform(-half * 0.8, half * 0.8);
                clear = true;
                for (size_t k = firstBox; k < s.bodies.size() && clear; ++k) {
                    const double dx = s.bodies[k].position.x - x;
                    const double dy = s.bodies[k].position.y - y;
                    clear = dx * dx + dy * dy > 250.0 * 250.0;
                }
            }
            r.origin = {x, y, terrainHeight(x, y) + 150.0};
            const double a = rng.uniform(-kPi, kPi);
            r.direction = toF(Vec3d{std::cos(a), std::sin(a), 0.0});
            r.maxDistance = 4000.0f;
        }
        s.rays.push_back(r);
    }
    s.rayRepeats = 5;
    s.frames = 1;
    return s;
}

// ---------------------------------------------------------------------------------------------
// ccd_bullets: small fast spheres (500 m/s) shot at a 2 cm wall.
// ---------------------------------------------------------------------------------------------
Scene makeCcdBullets(const SceneParams& p) {
    Scene s;
    s.name = "ccd_bullets";
    const int side = std::max(2, static_cast<int>(std::lround(20.0 * std::sqrt(p.scale))));
    s.description = std::to_string(side * side) + " spheres of 5 cm at 500 m/s against a wall 2 cm thick (CCD on)";
    s.gravity = {0.0f, 0.0f, 0.0f};
    const auto wall = addShape(s, box(1.0f, 1500.0f, 1500.0f));
    BodyDesc w;
    w.shape = wall;
    w.motion = Motion::Static;
    w.position = {0.0, 0.0, 1500.0};
    s.bodies.push_back(w);
    const auto bullet = addShape(s, sphere(5.0f));
    Rng rng(0xB0117E7u);
    for (int i = 0; i < side * side; ++i) {
        BodyDesc b;
        b.shape = bullet;
        b.ccd = true;
        b.linearDamping = 0.0f;
        b.angularDamping = 0.0f;
        b.position = {-3000.0 + rng.uniform(-1000.0, 1000.0), ((i % side) - 0.5 * (side - 1)) * 100.0,
                      1500.0 + ((i / side) - 0.5 * (side - 1)) * 100.0};
        b.linearVelocity = {50000.0f, 0.0f, 0.0f};
        s.bodies.push_back(b);
    }
    s.checks.ccdWall = true;
    s.checks.wallX = 1.0;
    finish(s, p, 120);
    return s;
}

} // namespace

const std::vector<SceneEntry>& sceneRegistry() {
    static const std::vector<SceneEntry> entries = {
        {"pile_1k", "1,000 mixed primitives dropped on a ground", [](const SceneParams& p) { return makePile(p, 1000, "pile_1k"); }},
        {"pile_10k", "10,000 mixed primitives dropped on a ground", [](const SceneParams& p) { return makePile(p, 10000, "pile_10k"); }},
        {"pyramid", "square pyramid of 1,496 boxes: stacking stability", makePyramid},
        {"many_pyramids", "36 pyramids of 91 boxes: independent islands", makeManyPyramids},
        {"joint_grid", "net of 3,600 spheres and 7,080 point joints held by one edge", makeJointGrid},
        {"ragdolls", "128 ragdolls (1,408 bodies, 1,280 joints)", makeRagdolls},
        {"convex_vs_mesh", "2,000 convex hulls on a triangle-mesh terrain", makeConvexVsMesh},
        {"raycast", "100,000 rays against a static terrain and boxes", makeRaycast},
        {"ccd_bullets", "400 spheres at 500 m/s against a thin wall", makeCcdBullets},
        {"far_pyramid", "pyramid far from the origin (large worlds)", makeFarPyramid},
    };
    return entries;
}

const SceneEntry* findScene(const std::string& name) {
    for (const auto& e : sceneRegistry()) {
        if (e.name == name) return &e;
    }
    return nullptr;
}

} // namespace cmp
