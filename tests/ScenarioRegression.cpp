// Ordinary game situations, run through the whole world: a body recycled between two steps, a floor swapped under
// crates, a pile of logs, a heavy door... Each scenario checks what a player would see (nothing falls through the
// floor, nothing keeps shaking), not the numbers of one version: a change of the solver must not break them.
//
// Without argument every scenario runs; with one, only the scenarios whose name contains it.

#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/constraints/Joints.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/cook/ConvexCooker.h"
#include "cyphys/dynamics/LocalPhysicsGrid.h"
#include "cyphys/systems/CharacterController.h"
#include "cyphys/systems/Ragdoll.h"
#include "cyphys/systems/SkeletalPhysics.h"
#include "cyphys/systems/Vehicle.h"
#include "cyphys/systems/XpbdSoftBody.h"
#include "cyphys/world/PhysicsWorld.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using cyphys::BodyDesc;
using cyphys::BodyId;
using cyphys::MotionType;
using cyphys::PhysicsWorld;
using cyskalyr::Quat;
using cyskalyr::Vec3;

int gFailures = 0;
const char* gScenario = "";

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] ScenarioRegression.cpp:" << line << " (" << gScenario << ") -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

using ShapePtr = std::shared_ptr<const cyphys::Shape>;

constexpr float kDt = 1.0f / 60.0f;

cyphys::PhysicsWorldConfig config(size_t threads = 1) {
    cyphys::PhysicsWorldConfig cfg;
    cfg.workerThreads = threads;
    return cfg;
}

cyskalyr::WorldRigidTransform at(double x, double y, double z, Quat rotation = Quat::identity()) {
    cyskalyr::WorldRigidTransform tf;
    tf.translation = {x, y, z};
    tf.rotation = rotation;
    return tf;
}

/// Convex shapes and compounds are the simple shape of the body; meshes and height fields its complex one.
BodyDesc bodyDesc(MotionType motion, ShapePtr shape, const cyskalyr::WorldRigidTransform& tf, float mass = 0.0f) {
    BodyDesc d;
    d.motionType = motion;
    d.transform = tf;
    d.massOverride = mass;
    if (shape->isConvex() || shape->type() == cyphys::ShapeType::Compound) {
        d.shape = std::move(shape);
    } else {
        d.complexShape = std::move(shape);
    }
    if (motion == MotionType::Static) {
        d.filter.channel = cyphys::CollisionChannel::WorldStatic;
    }
    return d;
}

BodyId add(PhysicsWorld& world, MotionType motion, ShapePtr shape, const cyskalyr::WorldRigidTransform& tf, float mass = 0.0f) {
    return world.createBody(bodyDesc(motion, std::move(shape), tf, mass));
}

ShapePtr box(float x, float y, float z) {
    return std::make_shared<cyphys::BoxShape>(Vec3{x, y, z});
}

ShapePtr cooked(const cyphys::cook::MeshInput& mesh) {
    auto result = cyphys::cook::cookTriangleMesh(mesh);
    CHECK(result.ok());
    return result.value;
}

/// A flat square floor of `cells` x `cells` squares of two triangles, facing up, at height z.
ShapePtr gridMesh(int cells, float cell, float z = 0.0f) {
    cyphys::cook::MeshInput mesh;
    for (int y = 0; y <= cells; ++y) {
        for (int x = 0; x <= cells; ++x) {
            mesh.vertices.push_back({static_cast<float>(x - cells / 2) * cell, static_cast<float>(y - cells / 2) * cell, z});
        }
    }
    const uint32_t row = static_cast<uint32_t>(cells) + 1;
    for (uint32_t y = 0; y + 1 < row; ++y) {
        for (uint32_t x = 0; x + 1 < row; ++x) {
            const uint32_t a = y * row + x;
            for (const uint32_t i : {a, a + 1, a + row + 1, a, a + row + 1, a + row}) {
                mesh.indices.push_back(i);
            }
        }
    }
    return cooked(mesh);
}

double height(const PhysicsWorld& world, BodyId id) {
    return world.getBodyTransform(id).translation.z;
}

void run(PhysicsWorld& world, int steps) {
    for (int i = 0; i < steps; ++i) {
        world.step(kDt);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// A slot of the body storage taken again between two steps (B1)

/// A projectile pool: a crate is destroyed and another body created before the next step, so it takes its slot. The
/// world is otherwise almost still, so only the pairs of the bodies that changed are searched again.
void recycledBody(bool meshFloor) {
    PhysicsWorld world(config());
    if (meshFloor) {
        (void)add(world, MotionType::Static, gridMesh(20, 500.0f), at(0, 0, 0));
    } else {
        (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
    }
    std::vector<BodyId> crates;
    for (int i = 0; i < 40; ++i) {
        crates.push_back(add(world, MotionType::Dynamic, box(20, 20, 20), at(-2000 + 100 * i, 0, 20.5), 10.0f));
    }
    run(world, 60);
    CHECK(world.destroyBody(crates[7]));
    const BodyId cube = add(world, MotionType::Dynamic, box(5, 5, 5), at(0, 1000, 5), 1.0f);
    CHECK(cube.index == crates[7].index); // the case under test
    double lowest = 5.0;
    for (int i = 0; i < 240; ++i) {
        world.step(kDt);
        lowest = (std::min)(lowest, height(world, cube));
    }
    CHECK(lowest > 4.5);
    CHECK(world.isBodySleeping(cube));
}

/// The floor itself is destroyed and created again between two steps, under crates.
void swappedFloor(bool meshFloor) {
    PhysicsWorld world(config());
    (void)add(world, MotionType::Static, box(10, 10, 10), at(9000, 0, -5000));
    const auto makeFloor = [&world, meshFloor] {
        return meshFloor ? add(world, MotionType::Static, gridMesh(20, 500.0f), at(0, 0, 0))
                         : add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
    };
    BodyId floor = makeFloor();
    std::vector<BodyId> crates;
    for (int i = 0; i < 40; ++i) {
        crates.push_back(add(world, MotionType::Dynamic, box(20, 20, 20), at(-2000 + 100 * i, 0, 20), 10.0f));
    }
    run(world, 10);
    const uint32_t slot = floor.index;
    CHECK(world.destroyBody(floor));
    floor = makeFloor();
    CHECK(floor.index == slot);
    double lowest = 20.0;
    double highest = 20.0;
    for (int i = 0; i < 240; ++i) {
        world.step(kDt);
        for (const BodyId crate : crates) {
            lowest = (std::min)(lowest, height(world, crate));
            highest = (std::max)(highest, height(world, crate));
        }
    }
    CHECK(lowest > 19.5);
    CHECK(highest < 20.5);
}

/// The slot changes hands several times, and layer, between two steps: only its last owner counts.
void slotRecycledTwice() {
    PhysicsWorld world(config());
    (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
    std::vector<BodyId> crates;
    for (int i = 0; i < 40; ++i) {
        crates.push_back(add(world, MotionType::Dynamic, box(20, 20, 20), at(-2000 + 100 * i, 0, 20.5), 10.0f));
    }
    run(world, 60);
    CHECK(world.destroyBody(crates[7]));
    const BodyId pillar = add(world, MotionType::Static, box(20, 20, 20), at(0, 1000, 20));
    CHECK(world.destroyBody(pillar));
    const BodyId cube = add(world, MotionType::Dynamic, box(5, 5, 5), at(0, 1000, 5), 1.0f);
    CHECK(cube.index == crates[7].index);
    run(world, 240);
    CHECK(std::fabs(height(world, cube) - 5.0) < 0.5);
    // A slot given back and not taken again leaves nothing behind either.
    CHECK(world.destroyBody(crates[8]));
    run(world, 2);
    CHECK(world.isBodyValid(crates[9]));
}

// ---------------------------------------------------------------------------------------------------------------
// Heavy or slender things held by a joint (B2)

/// The angle, in degrees, between where an axis of the body was and where it is.
float lean(const PhysicsWorld& world, BodyId id, const Quat& start, const Vec3& localAxis) {
    const Vec3 now = cyskalyr::rotate(world.getBodyTransform(id).rotation, localAxis);
    const Vec3 then = cyskalyr::rotate(start, localAxis);
    return std::acos(cyskalyr::clamp(cyskalyr::dot(now, then), -1.0f, 1.0f)) * 57.29578f;
}

/// A gate on a vertical hinge along its left side: the hinge alone keeps it upright. The locks must hold it the same
/// way whatever its mass: 100,000 t is a dam gate.
void heavyGates() {
    struct Gate { float mass; Vec3 half; };
    const Gate gates[] = {{20.0f, {50, 5, 100}},     {200.0f, {100, 10, 100}}, {400.0f, {100, 10, 100}},
                          {1500.0f, {250, 20, 150}}, {2.0e4f, {300, 30, 300}}, {1.0e8f, {300, 30, 300}}};
    for (const Gate& gate : gates) {
        PhysicsWorld world(config());
        cyphys::JointManager joints(world);
        const BodyId post = add(world, MotionType::Static, box(5, 5, 5), at(-gate.half.x - 10, 0, 300));
        const BodyId door = add(world, MotionType::Dynamic, box(gate.half.x, gate.half.y, gate.half.z), at(0, 0, 300), gate.mass);
        cyphys::JointDesc d;
        d.type = cyphys::JointType::Hinge;
        d.bodyA = post;
        d.bodyB = door;
        d.localFrameA.translation = {10, 0, 0};
        d.localFrameB.translation = {-gate.half.x, 0, 0};
        // The hinge turns about the X axis of its frame: that axis is set upright.
        d.localFrameA.rotation = d.localFrameB.rotation = Quat::fromAxisAngle(Vec3::unitY(), -0.5f * cyskalyr::kPi);
        CHECK(joints.createJoint(d).valid());
        float worst = 0.0f;
        for (int i = 0; i < 180; ++i) {
            world.step(kDt);
            worst = (std::max)(worst, lean(world, door, Quat::identity(), Vec3::unitZ()));
        }
        CHECK(worst < 0.5f);
        CHECK(std::fabs(height(world, door) - 300.0) < 2.0);
    }
}

/// A gate is held as well when it is open flat against the wall as when it is closed, and a hinge out of line is set
/// right as fast whatever the angle it is open at. A hinge, and the free joint with one axis left free.
void gateWideOpen() {
    for (const bool sixDof : {false, true}) {
        const auto hinge = [&](BodyId post, BodyId door) {
            cyphys::JointDesc d;
            d.type = sixDof ? cyphys::JointType::SixDof : cyphys::JointType::Hinge;
            d.bodyA = post;
            d.bodyB = door;
            if (sixDof) {
                d.angularAxes[0].motion = cyphys::AxisMotion::Free;
                for (int axis = 0; axis < 3; ++axis) {
                    d.linearAxes[axis].motion = cyphys::AxisMotion::Locked;
                    if (axis != 0) d.angularAxes[axis].motion = cyphys::AxisMotion::Locked;
                }
            }
            return d;
        };
        for (const float open : {0.0f, 1.57f, 2.5f, 3.0f, 3.1f, cyskalyr::kPi}) {
            PhysicsWorld world(config());
            cyphys::JointManager joints(world);
            const Quat turn = Quat::fromAxisAngle(Vec3::unitZ(), open);
            const Vec3 centre = cyskalyr::rotate(turn, Vec3{60, 0, 0});
            const BodyId post = add(world, MotionType::Static, box(5, 5, 5), at(0, 0, 300));
            BodyDesc gate = bodyDesc(MotionType::Dynamic, box(50, 5, 100), at(centre.x, centre.y, 300, turn), 20.0f);
            gate.allowSleep = false;
            const BodyId door = world.createBody(gate);
            cyphys::JointDesc d = hinge(post, door);
            d.localFrameA.rotation = d.localFrameB.rotation = Quat::fromAxisAngle(Vec3::unitY(), -0.5f * cyskalyr::kPi);
            d.localFrameB.translation = {-60, 0, 0};
            CHECK(joints.createJoint(d).valid());
            float worst = 0.0f;
            for (int i = 0; i < 600; ++i) {
                world.step(kDt);
                worst = (std::max)(worst, lean(world, door, Quat::identity(), Vec3::unitZ()));
            }
            CHECK(worst < 0.1f);
        }
        for (const float open : {0.0f, 2.8f, 3.1f, cyskalyr::kPi}) {
            for (const float tilt : {0.1f, 2.0f}) {
                PhysicsWorld world(config());
                world.setGravity(Vec3::zero());
                cyphys::JointManager joints(world);
                const BodyId post = add(world, MotionType::Static, box(5, 5, 5), at(0, 0, 0));
                const Quat rotation = Quat::fromAxisAngle(Vec3::unitY(), tilt) * Quat::fromAxisAngle(Vec3::unitX(), open);
                BodyDesc d = bodyDesc(MotionType::Dynamic, box(30, 10, 10), at(0, 0, 0, rotation), 20.0f);
                d.allowSleep = false;
                d.filter.blockMask = 0;
                const BodyId door = world.createBody(d);
                CHECK(joints.createJoint(hinge(post, door)).valid());
                run(world, tilt < 1.0f ? 12 : 60);
                CHECK(lean(world, door, Quat::identity(), Vec3::unitX()) < 0.1f);
            }
        }
    }
}

/// The same gate on a horizontal hinge, held up by the limit of the hinge: one angular row carries the weight.
void heavyGateOnItsLimit() {
    for (const float mass : {2.0e4f, 1.0e8f}) {
        PhysicsWorld world(config());
        cyphys::JointManager joints(world);
        const BodyId post = add(world, MotionType::Static, box(5, 5, 5), at(-310, 0, 300));
        const BodyId door = add(world, MotionType::Dynamic, box(300, 30, 300), at(0, 0, 300), mass);
        cyphys::JointDesc d;
        d.type = cyphys::JointType::Hinge;
        d.bodyA = post;
        d.bodyB = door;
        d.localFrameA.translation = {10, 0, 0};
        d.localFrameB.translation = {-300, 0, 0};
        d.localFrameA.rotation = d.localFrameB.rotation = Quat::fromAxisAngle(Vec3::unitZ(), 0.5f * cyskalyr::kPi);
        d.enableLimits = true;
        d.lowerLimit = -0.1f;
        d.upperLimit = 0.1f;
        CHECK(joints.createJoint(d).valid());
        run(world, 180);
        const float angle = lean(world, door, Quat::identity(), Vec3::unitX());
        CHECK(angle > 5.0f && angle < 6.5f); // 0.1 rad is 5.7 degrees
    }
}

/// Poles held at one end, 2 cm across and up to 20 m long: they answer a twist a million times more than a bend.
void longPoles() {
    const Quat turns[] = {Quat::fromAxisAngle(Vec3::unitY(), 0.5f * cyskalyr::kPi),
                          Quat::fromAxisAngle(cyskalyr::normalize(Vec3{0.3f, 1.0f, 0.2f}), 1.2f)};
    for (const cyphys::JointType type : {cyphys::JointType::Fixed, cyphys::JointType::Slider}) {
        for (const float length : {200.0f, 1000.0f, 2000.0f}) {
            for (const Quat& turn : turns) {
                PhysicsWorld world(config());
                cyphys::JointManager joints(world);
                const Vec3 axis = cyskalyr::rotate(turn, Vec3::unitZ());
                const Vec3 centre = axis * (0.5f * length + 3.0f);
                const BodyId socket = add(world, MotionType::Static, box(1, 1, 1), at(0, 0, 1500));
                const BodyId pole = add(world, MotionType::Dynamic, std::make_shared<cyphys::CylinderShape>(1.0f, 0.5f * length),
                                        at(centre.x, centre.y, 1500 + centre.z, turn), 20.0f);
                cyphys::JointDesc d;
                d.type = type;
                d.bodyA = socket;
                d.bodyB = pole;
                d.localFrameA.translation = axis * 3.0f;
                d.localFrameB.translation = {0, 0, -0.5f * length};
                d.localFrameB.rotation = cyskalyr::conjugate(turn);
                d.enableLimits = type == cyphys::JointType::Slider;
                d.lowerLimit = -1.0f;
                d.upperLimit = 1.0f;
                CHECK(joints.createJoint(d).valid());
                float worst = 0.0f;
                for (int i = 0; i < 180; ++i) {
                    world.step(kDt);
                    worst = (std::max)(worst, lean(world, pole, turn, Vec3::unitZ()));
                }
                CHECK(worst < 0.5f);
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Logs (B4)

const Quat kLying = Quat::fromAxisAngle(Vec3::unitY(), 0.5f * cyskalyr::kPi); // the Z axis of a shape along X

/// A log laid on two others, more or less along them, comes to rest; one point of contact per log let it rock.
void logOnTwoLogs() {
    for (const float radius : {3.0f, 30.0f}) {
        for (const float yaw : {0.0f, 0.002f, 0.01f, 0.03f, 0.06f, 0.1f, 0.2f, 0.4f}) {
            PhysicsWorld world(config());
            const ShapePtr log = std::make_shared<cyphys::CapsuleShape>(radius, radius * 3.3f);
            const double apart = radius * 0.8;
            (void)add(world, MotionType::Static, log, at(0, -apart, radius, kLying));
            (void)add(world, MotionType::Static, log, at(0, apart, radius, kLying));
            const double rest = radius + std::sqrt(4.0 * radius * radius - apart * apart);
            const BodyId top = add(world, MotionType::Dynamic, log,
                                   at(0, 0, rest + 0.3, Quat::fromAxisAngle(Vec3::unitZ(), yaw) * kLying), 50.0f);
            run(world, 300);
            CHECK(world.isBodySleeping(top));
            CHECK(height(world, top) > rest - 0.2 && height(world, top) < radius * 3.0);
        }
    }
}

/// Fifteen logs piled between two walls: all of them stop.
void pileOfLogs() {
    for (const float yaw : {0.0f, 0.01f, 0.03f}) {
        PhysicsWorld world(config());
        (void)add(world, MotionType::Static, box(3000, 3000, 50), at(0, 0, -50));
        (void)add(world, MotionType::Static, box(200, 10, 200), at(0, -100, 200));
        (void)add(world, MotionType::Static, box(200, 10, 200), at(0, 100, 200));
        const ShapePtr log = std::make_shared<cyphys::CapsuleShape>(28.0f, 100.0f);
        std::vector<BodyId> logs;
        for (int i = 0; i < 15; ++i) {
            const Quat turn = Quat::fromAxisAngle(Vec3::unitZ(), i % 2 == 0 ? yaw : -yaw) * kLying;
            logs.push_back(add(world, MotionType::Dynamic, log, at(0, -58 + 58 * (i % 3), 35 + (i / 3) * 62, turn), 50.0f));
        }
        run(world, 600);
        CHECK(std::all_of(logs.begin(), logs.end(), [&world](BodyId id) { return world.isBodySleeping(id); }));
        CHECK(std::all_of(logs.begin(), logs.end(), [&world](BodyId id) { return height(world, id) > 27.0; }));
    }
}

// ---------------------------------------------------------------------------------------------------------------
// B5, B6: triangles of a level or a terrain seen one at a time

/// A level floor of square cells, as a mesh or as a height field.
void addGridFloor(PhysicsWorld& world, float cell, bool heightField, float friction = 0.0f) {
    constexpr uint32_t kCells = 80;
    const float corner = -0.5f * kCells * cell;
    BodyDesc d;
    if (heightField) {
        d = bodyDesc(MotionType::Static,
                     std::make_shared<cyphys::HeightFieldShape>(kCells + 1, kCells + 1, cell, cell, std::vector<float>((kCells + 1) * (kCells + 1), 0.0f)),
                     at(corner, corner, 0));
    } else {
        d = bodyDesc(MotionType::Static, gridMesh(kCells, cell, 0.0f), at(0, 0, 0));
    }
    d.material.friction = friction;
    (void)world.createBody(d);
}

/// Slides a shape on a flat floor without friction: it must keep its speed, and stay level on the floor.
void slideOnGrid(const ShapePtr& shape, double z, Quat rotation = Quat::identity()) {
    for (const bool heightField : {false, true}) {
        for (const float cell : {50.0f, 100.0f}) {
            for (const float yaw : {0.0f, 0.3f}) {
                PhysicsWorld world(config());
                addGridFloor(world, cell, heightField);
                BodyDesc d = bodyDesc(MotionType::Dynamic, shape, at(-600, -100, z, Quat::fromAxisAngle(Vec3::unitZ(), yaw) * rotation), 50.0f);
                d.material.friction = 0.0f;
                d.linearDamping = 0.0f;
                d.angularDamping = 0.0f;
                d.linearVelocity = {600.0f, 130.0f, 0.0f};
                const BodyId id = world.createBody(d);
                float highest = 0.0f;
                float spin = 0.0f;
                for (int i = 0; i < 120; ++i) {
                    world.step(kDt);
                    highest = std::max(highest, std::abs(static_cast<float>(height(world, id) - z)));
                    spin = std::max(spin, cyskalyr::length(world.getBodyAngularVelocity(id)));
                }
                const Vec3 v = world.getBodyLinearVelocity(id);
                CHECK(std::hypot(v.x, v.y) > 610.0f); // of 613.9
                CHECK(highest < 0.5f);
                CHECK(spin < 0.5f); // rad/s
            }
        }
    }
}

/// The convex hull of a box, placed anywhere with respect to its pivot.
ShapePtr hullBox(Vec3 lower, Vec3 upper) {
    std::vector<Vec3> points;
    for (int i = 0; i < 8; ++i) {
        points.push_back({(i & 1) != 0 ? upper.x : lower.x, (i & 2) != 0 ? upper.y : lower.y, (i & 4) != 0 ? upper.z : lower.z});
    }
    return cyphys::cook::cookConvexHull(points).value;
}

/// The pivot of a crate is often on its base: the side of the floor it is on must not depend on it.
void slidingCrates() {
    slideOnGrid(box(25, 25, 25), 25);
    slideOnGrid(hullBox({-25, -25, -25}, {25, 25, 25}), 25);
    slideOnGrid(hullBox({-25, -25, 0}, {25, 25, 50}), 0);
    slideOnGrid(hullBox({-25, -25, 10}, {25, 25, 60}), -10);
    // The corner of a cube, on its big face: the centre of its bounds is outside of it, under the floor.
    const ShapePtr corner = cyphys::cook::cookConvexHull(std::vector<Vec3>{{0, 0, 0}, {60, 0, 0}, {0, 60, 0}, {0, 0, 60}}).value;
    slideOnGrid(corner, 60.0 / std::sqrt(3.0), Quat::fromTo(cyskalyr::normalize(Vec3{1, 1, 1}), Vec3{0, 0, -1}));
}

/// What lies on its round side does not feel the inner edges of the floor either.
void slidingDrums() {
    for (const Quat& lying : {kLying, Quat::fromAxisAngle(Vec3::unitX(), 0.5f * cyskalyr::kPi)}) {
        slideOnGrid(std::make_shared<cyphys::CapsuleShape>(25.0f, 40.0f), 25, lying);
        slideOnGrid(std::make_shared<cyphys::CylinderShape>(25.0f, 40.0f), 25, lying);
    }
    slideOnGrid(std::make_shared<cyphys::CylinderShape>(25.0f, 40.0f), 40);
}

/// A flat floor with a step of the given height at x = 0, facing -X, as one welded surface. `cells` splits it finer than
/// the two triangles per face of a hand-made level: its top then has inner edges close to the rim.
ShapePtr stepMesh(float stepHeight, int cells) {
    cyphys::cook::MeshInput mesh;
    const float width = 400.0f;
    // The profile, from the floor to the top: where each row of vertices is.
    std::vector<Vec3> profile;
    const auto stretch = [&](Vec3 from, Vec3 to) {
        for (int i = profile.empty() ? 0 : 1; i <= cells; ++i) {
            profile.push_back(from + (to - from) * (static_cast<float>(i) / static_cast<float>(cells)));
        }
    };
    stretch({-400, 0, 0}, {0, 0, 0});
    stretch({0, 0, 0}, {0, 0, stepHeight});
    stretch({0, 0, stepHeight}, {400, 0, stepHeight});
    const uint32_t row = static_cast<uint32_t>(cells) + 1;
    for (const Vec3& p : profile) {
        for (uint32_t i = 0; i < row; ++i) {
            mesh.vertices.push_back({p.x, width * (static_cast<float>(i) / static_cast<float>(cells) - 0.5f), p.z});
        }
    }
    for (uint32_t p = 0; p + 1 < profile.size(); ++p) {
        for (uint32_t i = 0; i + 1 < row; ++i) {
            const uint32_t a = p * row + i;
            for (const uint32_t v : {a, a + row, a + row + 1, a, a + row + 1, a + 1}) {
                mesh.indices.push_back(v);
            }
        }
    }
    return cooked(mesh);
}

/// A ball rolls against a kerb higher than its centre, by a few centimetres: it stops there. The top face of the kerb
/// used to take it for a ball sunk in it, and lifted it onto the kerb.
void ballAgainstKerb() {
    for (const int cells : {1, 16}) {
        for (const float radius : {8.0f, 11.0f, 14.0f}) {
            for (const double y : {0.0, 7.0, 25.0}) {
                PhysicsWorld world(config());
                (void)add(world, MotionType::Static, stepMesh(15.0f, cells), at(0, 0, 0));
                BodyDesc d = bodyDesc(MotionType::Dynamic, std::make_shared<cyphys::SphereShape>(radius), at(-100, y, radius), 5.0f);
                d.linearVelocity = {200.0f, 0.0f, 0.0f};
                const BodyId id = world.createBody(d);
                double highest = 0.0;
                for (int i = 0; i < 120; ++i) {
                    world.step(kDt);
                    highest = std::max(highest, height(world, id) - radius);
                }
                CHECK(highest < 1.0);
                CHECK(world.getBodyTransform(id).translation.x < 0.5 - radius);
            }
        }
    }
}

/// Things fall along the side of a platform, leaning on it: nothing holds them at the rim.
void fallAlongPlatform() {
    const ShapePtr shapes[] = {
        std::make_shared<cyphys::SphereShape>(20.0f),
        box(20, 20, 20),
        box(20, 20, 50),
        hullBox({-20, -20, -30}, {20, 20, 30}),
        std::make_shared<cyphys::CapsuleShape>(20.0f, 30.0f),
        std::make_shared<cyphys::CylinderShape>(20.0f, 30.0f),
    };
    for (const int cells : {1, 16}) {
        const ShapePtr platform = stepMesh(300.0f, cells);
        for (const ShapePtr& shape : shapes) {
            const float halfHeight = shape->localBounds().upper.z;
            for (const double y : {0.0, 3.0, 12.0, 21.0}) {
                for (const double drop : {5.0, 15.0, 35.0}) {
                    cyphys::PhysicsWorldConfig cfg = config();
                    cfg.gravity = {150.0f, 0.0f, -981.0f};
                    PhysicsWorld world(cfg);
                    BodyDesc floor = bodyDesc(MotionType::Static, platform, at(0, 0, 0));
                    floor.material.friction = 0.0f;
                    (void)world.createBody(floor);
                    BodyDesc d = bodyDesc(MotionType::Dynamic, shape, at(-20.02, y, 300.0 + halfHeight - drop), 10.0f);
                    d.material.friction = 0.0f;
                    const BodyId id = world.createBody(d);
                    const double start = height(world, id);
                    run(world, 30);
                    CHECK(height(world, id) < start - 110.0); // free fall: 122 cm
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// B3: cylinders on flat things

/// Drums and columns stand still on a level or a terrain, wherever they are put.
void standingDrums() {
    struct Drum { float radius; float halfHeight; };
    for (const Drum drum : {Drum{30, 45}, Drum{25, 150}}) {
        const ShapePtr shape = std::make_shared<cyphys::CylinderShape>(drum.radius, drum.halfHeight);
        for (const bool heightField : {false, true}) {
            for (const float cell : {25.0f, 100.0f, 400.0f}) {
                PhysicsWorld world(config());
                addGridFloor(world, cell, heightField, 0.6f);
                std::vector<BodyId> drums;
                std::vector<cyskalyr::DVec3> starts;
                for (int i = 0; i < 40; ++i) { // over a square of 8 m, never twice at the same place of a cell
                    const auto tf = at(-360 + 107.3 * (i % 8), -300 + 151.7 * (i / 8), drum.halfHeight + 0.5f);
                    drums.push_back(add(world, MotionType::Dynamic, shape, tf, 50.0f));
                    starts.push_back(tf.translation);
                }
                run(world, 300);
                for (size_t i = 0; i < drums.size(); ++i) {
                    CHECK(world.isBodySleeping(drums[i]));
                    const auto moved = world.getBodyTransform(drums[i]).translation - starts[i];
                    CHECK(std::hypot(moved.x, moved.y) < 0.5);
                }
            }
        }
    }
}

/// A drum whose centre is past the edge of a platform falls, whichever of the two was created first.
void drumPastTheEdge() {
    const ShapePtr drum = std::make_shared<cyphys::CylinderShape>(50.0f, 50.0f);
    const ShapePtr platforms[] = {
        box(100, 100, 20),
        hullBox({-100, -100, -20}, {100, 100, 20}),
        std::make_shared<cyphys::CylinderShape>(100.0f, 20.0f),
        stepMesh(500.0f, 1),
        stepMesh(500.0f, 16),
    };
    for (const ShapePtr& platform : platforms) {
        const bool mesh = !platform->isConvex();
        const auto platformAt = mesh ? at(0, 0, 0) : at(100, 0, 480);
        for (const double past : {10.0, 40.0, 48.0}) {
            for (const bool drumFirst : {false, true}) {
                PhysicsWorld world(config());
                BodyId id;
                if (drumFirst) id = add(world, MotionType::Dynamic, drum, at(-past, 0, 550), 20.0f);
                (void)add(world, MotionType::Static, platform, platformAt);
                if (!drumFirst) id = add(world, MotionType::Dynamic, drum, at(-past, 0, 550), 20.0f);
                run(world, 300);
                CHECK(height(world, id) < 450.0);
            }
        }
    }
}

/// Drums lying in a pile between two walls, side by side and on each other, come to rest.
void pileOfDrums() {
    for (const float yaw : {0.0f, 0.01f, 0.03f}) {
        PhysicsWorld world(config());
        (void)add(world, MotionType::Static, box(3000, 3000, 50), at(0, 0, -50));
        (void)add(world, MotionType::Static, box(200, 10, 200), at(0, -100, 200));
        (void)add(world, MotionType::Static, box(200, 10, 200), at(0, 100, 200));
        const ShapePtr drum = std::make_shared<cyphys::CylinderShape>(28.0f, 60.0f);
        std::vector<BodyId> drums;
        for (int i = 0; i < 15; ++i) {
            const Quat turn = Quat::fromAxisAngle(Vec3::unitZ(), i % 2 == 0 ? yaw : -yaw) * kLying;
            drums.push_back(add(world, MotionType::Dynamic, drum, at(0, -58 + 58 * (i % 3), 35 + (i / 3) * 62, turn), 50.0f));
        }
        run(world, 1200);
        CHECK(std::all_of(drums.begin(), drums.end(), [&world](BodyId id) { return world.isBodySleeping(id); }));
        CHECK(std::all_of(drums.begin(), drums.end(), [&world](BodyId id) { return height(world, id) > 27.0; }));
    }
}

// ---------------------------------------------------------------------------------------------------------------

/// B12: a crate at rest becomes kinematic and moves: it pushes another crate asleep on its way.
void crateTakenAsleep() {
    PhysicsWorld world(config(1));
    (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
    const BodyId taken = add(world, MotionType::Dynamic, box(50, 50, 50), at(-300, 0, 50), 100.0f);
    const BodyId other = add(world, MotionType::Dynamic, box(30, 30, 30), at(0, 0, 30), 20.0f);
    run(world, 200);
    CHECK(world.isBodySleeping(taken) && world.isBodySleeping(other));
    world.setBodyMotionType(taken, MotionType::Kinematic);
    world.setBodyLinearVelocity(taken, {200, 0, 0});
    run(world, 180);
    CHECK(std::fabs(world.getBodyTransform(taken).translation.x - 300.0) < 1.0);
    CHECK(world.getBodyTransform(other).translation.x > 379.0);

    // Given back to the solver, it falls asleep where it is.
    world.setBodyMotionType(taken, MotionType::Dynamic, 100.0f);
    run(world, 200);
    CHECK(world.isBodySleeping(taken) && world.isBodySleeping(other));
}

/// B13: crates asleep on something, three of them in a stack, and one asleep on the floor far from there.
struct Sleepers {
    PhysicsWorld world{config(1)};
    BodyId support;
    BodyId crates[3];
    BodyId away;

    explicit Sleepers(MotionType supportType, const ShapePtr& shape = box(100, 100, 20)) {
        (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
        BodyDesc d = bodyDesc(supportType, shape, at(0, 0, 200), 500.0f);
        if (shape->type() == cyphys::ShapeType::TriangleMesh) {
            d.shape = nullptr;
            d.complexShape = shape;
        }
        if (supportType == MotionType::Dynamic) { // on a block
            d.transform = at(0, 0, 20);
        }
        support = world.createBody(d);
        const double top = d.transform.translation.z + static_cast<double>(shape->localBounds().upper.z);
        for (int i = 0; i < 3; ++i) {
            crates[i] = add(world, MotionType::Dynamic, box(20, 20, 20), at(0, 0, top + 20 + 40 * i), 10.0f);
        }
        away = add(world, MotionType::Dynamic, box(20, 20, 20), at(1000, 0, 20), 10.0f);
        run(world, 200);
        CHECK(asleep() == 3 && world.isBodySleeping(away));
    }
    int asleep() const {
        int n = 0;
        for (const BodyId id : crates) n += world.isBodySleeping(id) ? 1 : 0;
        return n;
    }
    /// The heights of the three crates once at rest on something whose top is at `top`.
    bool restAt(double top) {
        run(world, 300);
        bool ok = world.isBodySleeping(away);
        for (int i = 0; i < 3; ++i) {
            const double z = world.getBodyTransform(crates[i]).translation.z;
            ok = ok && z > top && z < top + 125.0 && std::fabs(z - (top + 20 + 40 * i)) < 1.0;
        }
        return ok;
    }
};

/// B13: sleepers fall when what they rest on is destroyed, moved or changed, and sleep on when nothing changes.
void supportGoes() {
    for (const MotionType type : {MotionType::Static, MotionType::Kinematic}) {
        Sleepers destroyed(type);
        CHECK(destroyed.world.destroyBody(destroyed.support));
        run(destroyed.world, 90);
        CHECK(destroyed.world.getBodyTransform(destroyed.crates[2]).translation.z < 150.0);
        Sleepers moved(type);
        moved.world.setBodyTransform(moved.support, at(500, 0, 200));
        run(moved.world, 90);
        CHECK(moved.world.getBodyTransform(moved.crates[2]).translation.z < 150.0);
        Sleepers movedThenDestroyed(type);
        movedThenDestroyed.world.setBodyTransform(movedThenDestroyed.support, at(500, 0, 200));
        CHECK(movedThenDestroyed.world.destroyBody(movedThenDestroyed.support));
        run(movedThenDestroyed.world, 90);
        CHECK(movedThenDestroyed.world.getBodyTransform(movedThenDestroyed.crates[2]).translation.z < 150.0);
        Sleepers still(type);
        for (int i = 0; i < 30; ++i) { // set at every step where it is, as a game may do
            still.world.setBodyTransform(still.support, still.world.getBodyTransform(still.support));
            run(still.world, 1);
            CHECK(still.asleep() == 3);
        }
        CHECK(still.restAt(220.0));
    }
    Sleepers pulled(MotionType::Dynamic);
    pulled.world.setBodyTransform(pulled.support, at(500, 0, 20));
    CHECK(pulled.restAt(0.0));
    Sleepers middle(MotionType::Static);
    CHECK(middle.world.destroyBody(middle.crates[1]));
    run(middle.world, 200);
    CHECK(std::fabs(middle.world.getBodyTransform(middle.crates[2]).translation.z - 280.0) < 1.0);

    // A mesh lowered in place.
    cyphys::cook::MeshInput plate;
    plate.vertices = {{-100, -100, 20}, {100, -100, 20}, {100, 100, 20}, {-100, 100, 20}};
    plate.indices = {0, 1, 2, 0, 2, 3};
    auto cookedMesh = cyphys::cook::cookTriangleMesh(plate);
    CHECK(cookedMesh.ok());
    Sleepers onMesh(MotionType::Static, cookedMesh.value);
    std::vector<Vec3> lowered = cookedMesh.value->vertices();
    for (Vec3& v : lowered) v.z -= 100.0f;
    CHECK(cookedMesh.value->refitVertices(lowered));
    onMesh.world.notifyShapeBoundsChanged(onMesh.support);
    CHECK(onMesh.restAt(120.0));

    // No longer held by what they still touch.
    Sleepers excluded(MotionType::Static);
    for (const BodyId id : excluded.crates) excluded.world.addCollisionExclusion(excluded.support, id);
    CHECK(excluded.restAt(0.0));
    // Gravity: the same one about lets them sleep, another one does not.
    Sleepers floating(MotionType::Static);
    floating.world.setGravity({0, 5, -978});
    CHECK(floating.asleep() == 3);
    floating.world.setGravity({0, 0, 400});
    run(floating.world, 60);
    CHECK(floating.world.getBodyTransform(floating.away).translation.z > 100.0);
}

/// B13: what a static body or a trigger, created or brought over sleepers, does to them.
void newNeighbours() {
    struct Listener final : cyphys::IContactListener {
        int added = 0;
        void onContactAdded(const cyphys::ContactEvent&) override { ++added; }
    };
    Sleepers walled(MotionType::Static);
    (void)add(walled.world, MotionType::Static, box(50, 50, 200), at(-60, 0, 300)); // 10 cm into the crates
    run(walled.world, 120);
    CHECK(walled.world.getBodyTransform(walled.crates[0]).translation.x > 9.0);

    for (const bool brought : {false, true}) {
        Sleepers zoned(MotionType::Static);
        Listener listener;
        zoned.world.setContactListener(&listener);
        BodyDesc zone = bodyDesc(MotionType::Static, box(200, 200, 200), at(brought ? 3000 : 0, 0, 300), 0.0f);
        zone.isTrigger = true;
        const BodyId id = zoned.world.createBody(zone);
        run(zoned.world, 5);
        if (brought) {
            CHECK(listener.added == 0);
            zoned.world.setBodyTransform(id, at(0, 0, 300));
            run(zoned.world, 5);
        }
        CHECK(listener.added >= 3);
        zoned.world.setContactListener(nullptr);
        CHECK(zoned.restAt(220.0)); // and they sleep again
        CHECK(zoned.asleep() == 3);
    }
}

/// B13: a lamp asleep falls when its anchor is destroyed, and follows it when it is moved.
void lampAsleep() {
    for (const MotionType type : {MotionType::Static, MotionType::Kinematic}) {
        for (const bool destroyed : {false, true}) {
            PhysicsWorld world(config(1));
            cyphys::JointManager joints(world);
            (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
            const BodyId anchor = add(world, type, box(10, 10, 10), at(0, 0, 500));
            const BodyId lamp = add(world, MotionType::Dynamic, box(20, 20, 20), at(0, 0, 450), 10.0f);
            cyphys::JointDesc d;
            d.type = cyphys::JointType::Fixed;
            d.bodyA = anchor;
            d.bodyB = lamp;
            d.localFrameA.translation = {0, 0, -25};
            d.localFrameB.translation = {0, 0, 25};
            (void)joints.createJoint(d);
            run(world, 180);
            CHECK(world.isBodySleeping(lamp));
            if (destroyed) {
                CHECK(world.destroyBody(anchor));
            } else {
                world.setBodyTransform(anchor, at(80, 0, 500));
            }
            run(world, 200);
            const cyskalyr::DVec3 p = world.getBodyTransform(lamp).translation;
            CHECK(std::fabs(p.z - (destroyed ? 20.0 : 450.0)) < 1.0);
            CHECK(destroyed || std::fabs(p.x - 80.0) < 1.0);
            CHECK(world.isBodySleeping(lamp));
        }
    }
}

/// B14: a trigger tells when a kinematic body enters it and leaves it, static or kinematic as it is itself. Two bodies
/// that are not dynamic and not triggers have no contact.
void liftThroughTrigger() {
    struct Listener final : cyphys::IContactListener {
        int added = 0;
        int removed = 0;
        bool triggers = true;
        void onContactAdded(const cyphys::ContactEvent& e) override {
            ++added;
            triggers = triggers && e.isTrigger;
        }
        void onContactRemoved(BodyId, BodyId) override { ++removed; }
    };
    for (const bool zoneIsTrigger : {true, false}) {
        for (const MotionType zoneType : {MotionType::Static, MotionType::Kinematic}) {
            for (const bool liftFirst : {true, false}) {
                PhysicsWorld world(config(1));
                Listener listener;
                world.setContactListener(&listener);
                BodyDesc zone = bodyDesc(zoneType, box(100, 100, 100), at(0, 0, 300), 0.0f);
                zone.isTrigger = zoneIsTrigger;
                BodyId lift;
                if (liftFirst) lift = add(world, MotionType::Kinematic, box(50, 50, 10), at(0, 0, 0));
                (void)world.createBody(zone);
                if (!liftFirst) lift = add(world, MotionType::Kinematic, box(50, 50, 10), at(0, 0, 0));
                world.setBodyLinearVelocity(lift, {0, 0, 300});
                run(world, 30);
                CHECK(listener.added == 0);
                run(world, 30); // at 300, inside
                CHECK(listener.added == (zoneIsTrigger ? 1 : 0) && listener.removed == 0);
                world.setBodyLinearVelocity(lift, {0, 0, 0}); // it stops there a while
                run(world, 30);
                CHECK(listener.added == (zoneIsTrigger ? 1 : 0) && listener.removed == 0);
                world.setBodyLinearVelocity(lift, {0, 0, 300});
                run(world, 40);
                CHECK(listener.added == listener.removed);
                CHECK(listener.triggers);
                CHECK(std::fabs(world.getBodyTransform(lift).translation.z - 500.0) < 1.0);
            }
        }
    }
}

/// B8: a cloth let go above something rests on it, or falls to the floor when that is nothing it should touch.
/// Returns the height of its lowest particle.
double dropCloth(const BodyDesc& under, const cyphys::XpbdSettings& settings = {}) {
    PhysicsWorld world(config(1));
    (void)add(world, MotionType::Static, box(2000, 2000, 50), at(0, 0, -50));
    (void)world.createBody(under);
    cyphys::XpbdSoftBody cloth({-50, -50, 160}, settings);
    cloth.buildClothGrid(11, 11, 10.0f, 0.05f, 0.0f, 1e-4f, false);
    for (int i = 0; i < 90; ++i) {
        cloth.step(world, kDt);
        world.step(kDt);
    }
    CHECK(cloth.allFinite());
    double lowest = 1e9;
    for (size_t i = 0; i < cloth.particles().size(); ++i) {
        lowest = (std::min)(lowest, cloth.particleWorldPosition(i).z);
    }
    return lowest;
}

void clothTouches() {
    const auto under = [](const ShapePtr& shape, const ShapePtr& complexShape, double z) {
        BodyDesc d;
        d.motionType = MotionType::Static;
        d.shape = shape;
        d.complexShape = complexShape;
        d.transform = at(0, 0, z);
        return d;
    };
    const auto rests = [](double lowest) { return lowest > 99.0 && lowest < 106.0; };
    const auto falls = [](double lowest) { return lowest > -1.0 && lowest < 6.0; };
    const ShapePtr block = box(80, 80, 50);

    // What blocks it, whatever its shape: the top of each is at 100.
    CHECK(rests(dropCloth(under(block, nullptr, 50))));
    CHECK(rests(dropCloth(under(std::make_shared<cyphys::CylinderShape>(90.0f, 50.0f), nullptr, 50))));
    CHECK(rests(dropCloth(under(nullptr, gridMesh(8, 50.0f, 0.0f), 100))));
    std::vector<cyphys::SubShape> halves(2);
    halves[0].shape = box(80, 40, 10);
    halves[0].localTransform.translation = {0, -40, 40};
    halves[1].shape = box(40, 80, 10); // turned a quarter turn
    halves[1].localTransform = {{0, 40, 40}, cyskalyr::Quat::fromAxisAngle({0, 0, 1}, 0.5f * cyskalyr::kPi)};
    std::vector<cyphys::SubShape> nested(1);
    nested[0].shape = std::make_shared<cyphys::CompoundShape>(halves);
    CHECK(rests(dropCloth(under(std::make_shared<cyphys::CompoundShape>(halves), nullptr, 50))));
    CHECK(rests(dropCloth(under(std::make_shared<cyphys::CompoundShape>(nested), nullptr, 50))));

    // A cylinder lying down: held by its side.
    BodyDesc log = under(std::make_shared<cyphys::CylinderShape>(50.0f, 80.0f), nullptr, 50);
    log.transform.rotation = kLying;
    cyphys::XpbdSettings rough{};
    rough.friction = 5.0f;
    CHECK(dropCloth(log, rough) > 6.0);

    // What does not block it.
    BodyDesc zone = under(block, nullptr, 50);
    zone.isTrigger = true;
    CHECK(falls(dropCloth(zone)));
    BodyDesc ghost = under(block, nullptr, 50);
    ghost.filter.blockMask = 0;
    CHECK(falls(dropCloth(ghost)));
    ghost.filter.overlapMask = cyphys::kAllChannelsMask;
    CHECK(falls(dropCloth(ghost)));
    cyphys::XpbdSettings hair{};
    hair.filter.blockMask = ~cyphys::channelBit(cyphys::CollisionChannel::Pawn);
    BodyDesc pawn = under(block, nullptr, 50);
    pawn.filter.channel = cyphys::CollisionChannel::Pawn;
    CHECK(falls(dropCloth(pawn, hair)));
}

/// A car of 1,200 kg on four wheels, its chassis centred on (x, 0, z).
struct Car {
    BodyId chassis;
    cyphys::VehicleController controller;

    Car(PhysicsWorld& world, double x, double z) : chassis(addChassis(world, x, z)), controller(world, describe(chassis)) {}

    void drive(PhysicsWorld& world, const cyphys::VehicleInput& input, int steps) {
        for (int i = 0; i < steps; ++i) {
            controller.update(input, kDt);
            world.step(kDt);
        }
    }

private:
    static BodyId addChassis(PhysicsWorld& world, double x, double z) {
        BodyDesc d;
        d.motionType = MotionType::Dynamic;
        d.shape = box(200, 90, 35);
        d.transform = at(x, 0, z);
        d.massOverride = 1200.0f;
        d.linearDamping = 0.0f; // the air stands still: it would hold back the car on a fast ferry
        d.filter.channel = cyphys::CollisionChannel::Vehicle;
        return world.createBody(d);
    }
    static cyphys::VehicleDesc describe(BodyId chassis) {
        cyphys::VehicleDesc d;
        d.chassisBody = chassis;
        for (int i = 0; i < 4; ++i) {
            cyphys::WheelDesc wheel;
            wheel.chassisAttachment = {(i < 2) ? 130.0f : -130.0f, (i % 2 == 0) ? -85.0f : 85.0f, -20.0f};
            wheel.isSteerable = i < 2;
            wheel.antiRollPairIndex = i ^ 1;
            d.wheels.push_back(wheel);
        }
        return d;
    }
};

const cyphys::VehicleInput kBraked{0.0f, 1.0f, 0.0f, true};

/// B9: a braked car goes with the ferry it stands on, and drives on it as on the ground.
void carOnFerry() {
    PhysicsWorld world(config(1));
    const BodyId ferry = add(world, MotionType::Kinematic, box(5000, 600, 50), at(0, 0, -50));
    Car car(world, 0, 95);
    car.drive(world, kBraked, 120);
    const auto onFerry = [&] { return world.getBodyTransform(car.chassis).translation - world.getBodyTransform(ferry).translation; };

    const cyskalyr::DVec3 parked = onFerry();
    for (int i = 0; i < 60; ++i) { // from 0 to 2 m/s in 1 s
        world.setBodyLinearVelocity(ferry, {200.0f * static_cast<float>(i + 1) / 60.0f, 0, 0});
        car.drive(world, kBraked, 1);
    }
    car.drive(world, kBraked, 240);
    CHECK(cyskalyr::length(onFerry() - parked) < 5.0);
    CHECK(std::fabs(world.getBodyLinearVelocity(car.chassis).x - 200.0f) < 1.0f);
    CHECK(world.getBodyTransform(ferry).translation.x > 800.0);

    // The same throttle gives the same speed on the ferry at 20 m/s as on the shore, in the same gear.
    PhysicsWorld shore(config(1));
    (void)add(shore, MotionType::Static, box(50000, 600, 50), at(0, 0, -50));
    Car reference(shore, 0, 95);
    reference.drive(shore, kBraked, 120);
    world.setBodyLinearVelocity(ferry, {2000, 0, 0});
    world.setBodyLinearVelocity(car.chassis, {2000, 0, 0});
    car.drive(world, kBraked, 60);
    const cyphys::VehicleInput throttle{0.5f, 0.0f, 0.0f, false};
    car.drive(world, throttle, 60);
    reference.drive(shore, throttle, 60);
    const float relative = world.getBodyLinearVelocity(car.chassis).x - 2000.0f;
    CHECK(relative > 100.0f && std::fabs(relative - reference.controller.forwardSpeed()) < 5.0f);
    CHECK(car.controller.currentGear() == reference.controller.currentGear());
}

/// B9: what a car takes from a dynamic body, that body receives: a car lands and brakes on a raft adrift, without
/// gravity of its own. The momentum of the two is that of the start, plus the weight of the car.
void carOnRaft() {
    for (const float mass : {1500.0f, 2000.0f, 10000.0f}) {
        PhysicsWorld world(config(1));
        BodyDesc d = bodyDesc(MotionType::Dynamic, box(1500, 300, 20), at(0, 0, -20), mass);
        d.gravityFactor = 0.0f;
        d.linearDamping = 0.0f;
        d.angularDamping = 0.0f;
        const BodyId raft = world.createBody(d);
        Car car(world, 0, 90);
        world.setBodyLinearVelocity(car.chassis, {600, 0, 0});
        car.drive(world, kBraked, 90);
        const Vec3 vCar = world.getBodyLinearVelocity(car.chassis);
        const Vec3 vRaft = world.getBodyLinearVelocity(raft);
        const float along = (1200.0f * vCar.x + mass * vRaft.x) / (1200.0f * 600.0f);
        const float down = (1200.0f * vCar.z + mass * vRaft.z) / (1200.0f * -981.0f * 1.5f);
        CHECK(along > 0.99f && along < 1.01f);
        CHECK(down > 0.99f && down < 1.01f);
        CHECK(std::fabs(vCar.x - vRaft.x) < 25.0f); // stopped on it (both turn a little about the other)
    }
}

/// B9: on plates lying on the ground, light or heavy, a car still holds on a slope, gathers speed and brakes, and no
/// plate is thrown away.
void carOnLoosePlates() {
    for (const float mass : {10.0f, 100.0f, 1000.0f}) {
        cyphys::PhysicsWorldConfig cfg = config(1);
        cfg.gravity = {981.0f * std::sin(0.1f), 0, -981.0f * std::cos(0.1f)};
        PhysicsWorld world(cfg);
        (void)add(world, MotionType::Static, box(20000, 2000, 50), at(0, 0, -50));
        std::vector<BodyId> plates;
        for (int i = -3; i < 25; ++i) {
            plates.push_back(add(world, MotionType::Dynamic, box(95, 150, 3), at(200.0 * i, 0, 3), mass));
        }
        run(world, 10);
        Car car(world, 0, 95);
        car.drive(world, kBraked, 120);
        const double parked = world.getBodyTransform(car.chassis).translation.x;
        car.drive(world, kBraked, 120);
        CHECK(std::fabs(world.getBodyTransform(car.chassis).translation.x - parked) < 6.0);
        car.drive(world, {0.4f, 0.0f, 0.0f, false}, 90);
        CHECK(car.controller.forwardSpeed() > 400.0f);
        car.drive(world, kBraked, 150);
        CHECK(std::fabs(car.controller.forwardSpeed()) < 10.0f);
        CHECK(lean(world, car.chassis, Quat::identity(), Vec3::unitZ()) < 3.0f);
        for (const BodyId plate : plates) {
            const cyskalyr::DVec3 p = world.getBodyTransform(plate).translation;
            CHECK(p.z > 0.0 && p.z < 30.0 && std::fabs(p.y) < 300.0);
        }
    }
}

/// B10: a bush that only blocks the view stops nothing, and continuous collision stops a ball where the contacts do.
void throughSightBlockers() {
    const auto ballStopsAt = [](const BodyDesc& obstacle, bool ccd) {
        PhysicsWorld world(config(1));
        (void)world.createBody(obstacle);
        BodyDesc d = bodyDesc(MotionType::Dynamic, std::make_shared<cyphys::SphereShape>(10.0f), at(-300, 0, 0), 1.0f);
        d.linearVelocity = {3000, 0, 0};
        d.gravityFactor = 0.0f;
        d.enableCcd = ccd;
        const BodyId ball = world.createBody(d);
        run(world, 30);
        return world.getBodyTransform(ball).translation.x;
    };
    BodyDesc bush;
    bush.motionType = MotionType::Static;
    bush.visibilityShape = box(60, 300, 100);
    CHECK(ballStopsAt(bush, false) > 1000.0);
    CHECK(ballStopsAt(bush, true) > 1000.0);

    // A thick simple shape around a thin complex one: the contacts use the simple one.
    BodyDesc wall = bush;
    wall.shape = box(60, 300, 100);
    wall.complexShape = box(5, 300, 100);
    CHECK(ballStopsAt(wall, false) < -60.0);
    CHECK(ballStopsAt(wall, true) < -60.0 && ballStopsAt(wall, true) > -80.0);
    // The other way round: only the trunk of a tree stops a ball, not its leaves.
    wall.shape = box(5, 300, 100);
    wall.complexShape = box(60, 300, 100);
    CHECK(ballStopsAt(wall, true) > -20.0 && ballStopsAt(wall, true) < -10.0);

    PhysicsWorld world(config(1));
    (void)add(world, MotionType::Static, box(2000, 2000, 50), at(0, 0, -50));
    bush.transform = at(300, 0, 100);
    (void)world.createBody(bush);
    cyphys::CharacterController character(world, {0, 0, 92});
    for (int i = 0; i < 90; ++i) {
        character.update({400, 0, 0}, kDt);
        world.step(kDt);
    }
    CHECK(std::fabs(character.position().x - 600.0) < 1.0);

    // Tall grass under a car: the wheels stand on the ground.
    BodyDesc grass = bush;
    grass.visibilityShape = box(300, 300, 20);
    grass.transform = at(-1000, 0, 20);
    (void)world.createBody(grass);
    Car car(world, -1000, 95);
    car.drive(world, kBraked, 60);
    for (const cyphys::WheelState& wheel : car.controller.wheelStates()) {
        CHECK(wheel.inContact && std::fabs(wheel.contactPoint.z) < 0.1);
    }
}

/// B11: walking into an object pushes it along, whatever its mass, and never throws it away.
void walkingIntoObjects() {
    struct Object { ShapePtr shape; float z; float mass; bool light; };
    const ShapePtr ball = std::make_shared<cyphys::SphereShape>(11.0f);
    const Object objects[] = {{ball, 11, 0.05f, true},          {ball, 11, 0.45f, true},          {ball, 11, 10.0f, true},
                              {box(30, 30, 30), 30, 0.5f, true}, {box(30, 30, 30), 30, 5.0f, true}, {box(30, 30, 30), 30, 40.0f, false}};
    for (const Object& object : objects) {
        PhysicsWorld world(config(1));
        (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
        const BodyId id = add(world, MotionType::Dynamic, object.shape, at(130, 0, object.z), object.mass);
        cyphys::CharacterController character(world, {0, 0, 92});
        float fastest = 0.0f;
        for (int i = 0; i < 90; ++i) {
            character.update({400, 0, 0}, kDt);
            fastest = (std::max)(fastest, cyskalyr::length(world.getBodyLinearVelocity(id)));
            world.step(kDt);
            fastest = (std::max)(fastest, cyskalyr::length(world.getBodyLinearVelocity(id)));
        }
        CHECK(fastest < 420.0f);
        CHECK(world.getBodyTransform(id).translation.x > 135.0); // but it gives way
        if (object.light) {
            CHECK(character.position().x > 500.0); // 600 without anything in the way
        }
    }
}

/// A long floor whose top goes through the origin, going down along X by `angle`: a box, a mesh or a height field.
struct Slope {
    Quat rotation;
    Vec3 down;
    Vec3 up;
};

enum class Ground { Box, Mesh, HeightField };
constexpr Ground kGrounds[] = {Ground::Box, Ground::Mesh, Ground::HeightField};

Slope addSlope(PhysicsWorld& world, Ground ground, float angle, float friction) {
    const Quat q = Quat::fromAxisAngle(Vec3::unitY(), angle);
    ShapePtr shape;
    Vec3 pivot = Vec3::zero(); // where the pivot of the shape is, from the middle of its top
    if (ground == Ground::Box) {
        shape = box(3000, 600, 50);
        pivot = {0, 0, -50};
    } else if (ground == Ground::Mesh) {
        shape = gridMesh(60, 100.0f, 0.0f);
    } else {
        shape = std::make_shared<cyphys::HeightFieldShape>(61u, 61u, 100.0f, 100.0f, std::vector<float>(61 * 61, 0.0f));
        pivot = {-3000, -3000, 0};
    }
    pivot = cyskalyr::rotate(q, pivot);
    BodyDesc d = bodyDesc(MotionType::Static, shape, at(pivot.x, pivot.y, pivot.z, q));
    d.material.friction = friction;
    (void)world.createBody(d);
    return {q, cyskalyr::rotate(q, Vec3::unitX()), cyskalyr::rotate(q, Vec3::unitZ())};
}

/// On a slope, a crate holds or slides, and a ball, a drum and a capsule roll, as the textbook says.
void crateAndBallOnSlope() {
    const float angle = 0.35f; // 20 degrees
    const float g = cyphys::kStandardGravity;
    const Quat across = Quat::fromAxisAngle(Vec3::unitX(), 0.5f * cyskalyr::kPi); // the axis of a drum along Y
    // A capsule is a cylinder and two half balls: I / (m r^2) of the whole.
    const float cylinderPart = 2.0f * 40.0f;
    const float ballPart = 4.0f / 3.0f * 25.0f;
    const float capsuleInertia = (0.5f * cylinderPart + 0.4f * ballPart) / (cylinderPart + ballPart);
    struct Case { ShapePtr shape; float friction; float acceleration; Quat rotation = Quat::identity(); };
    const Case cases[] = {
        {box(25, 25, 25), 0.5f, 0.0f},
        {box(25, 25, 25), 0.2f, g * (std::sin(angle) - 0.2f * std::cos(angle))},
        {std::make_shared<cyphys::SphereShape>(25.0f), 0.8f, g * std::sin(angle) / 1.4f},
        {std::make_shared<cyphys::CylinderShape>(25.0f, 40.0f), 0.8f, g * std::sin(angle) / 1.5f, across},
        {std::make_shared<cyphys::CapsuleShape>(25.0f, 40.0f), 0.8f, g * std::sin(angle) / (1.0f + capsuleInertia), across},
    };
    for (const Ground ground : kGrounds) {
        for (const Case& c : cases) {
            PhysicsWorld world(config());
            const Slope slope = addSlope(world, ground, angle, c.friction);
            const Vec3 start = slope.down * -2000.0f + slope.up * 25.0f;
            BodyDesc d = bodyDesc(MotionType::Dynamic, c.shape, at(start.x, start.y, start.z, slope.rotation * c.rotation), 20.0f);
            d.material.friction = c.friction;
            d.linearDamping = 0.0f;
            d.angularDamping = 0.0f;
            const BodyId id = world.createBody(d);
            run(world, 120);
            const Vec3 moved = Vec3(world.getBodyTransform(id).translation) - start;
            CHECK(std::abs(cyskalyr::dot(moved, slope.down) - 0.5f * c.acceleration * 4.0f) < 2.0f); // cm, of up to 480
            CHECK(std::abs(moved.y) < 0.5f);
            CHECK(std::abs(cyskalyr::dot(moved, slope.up)) < 0.2f);
            CHECK(world.isBodySleeping(id) == (c.acceleration == 0.0f));
        }
    }
}

/// A ball bounces back to e^2 of the height it fell from, on any ground.
void bouncingBall() {
    for (const Ground ground : kGrounds) {
        for (const float restitution : {0.0f, 0.5f, 0.8f, 1.0f}) {
            PhysicsWorld world(config());
            (void)addSlope(world, ground, 0.0f, 0.5f);
            BodyDesc d = bodyDesc(MotionType::Dynamic, std::make_shared<cyphys::SphereShape>(20.0f), at(13, 27, 220), 5.0f);
            d.material.restitution = restitution;
            d.linearDamping = 0.0f;
            const BodyId id = world.createBody(d);
            double top = 0.0;
            bool bounced = false;
            for (int i = 0; i < 100; ++i) { // it falls for 38 steps
                world.step(kDt);
                bounced = bounced || height(world, id) < 23.0;
                if (bounced && world.getBodyLinearVelocity(id).z > 0.0f) {
                    top = std::max(top, height(world, id) - 20.0);
                }
            }
            CHECK(bounced);
            CHECK(std::abs(top - 200.0 * restitution * restitution) < 6.0);
        }
    }
}

/// A weight hung on a point swings with the right period, and as wide after 20 s as at the start.
void pendulum() {
    const float length = 200.0f;
    // The period of a pendulum of this amplitude: 2 pi sqrt(L / g) (1 + a^2 / 16 + 11 a^4 / 3072).
    for (const float amplitude : {0.1f, 1.0f}) {
        PhysicsWorld world(config());
        cyphys::JointManager joints(world);
        const BodyId hook = add(world, MotionType::Static, box(5, 5, 5), at(0, 0, 0));
        const Vec3 arm{length * std::sin(amplitude), 0.0f, -length * std::cos(amplitude)};
        BodyDesc d = bodyDesc(MotionType::Dynamic, std::make_shared<cyphys::SphereShape>(1.0f), at(arm.x, 0, arm.z), 10.0f);
        d.linearDamping = 0.0f;
        d.angularDamping = 0.0f;
        d.allowSleep = false;
        const BodyId weight = world.createBody(d);
        cyphys::JointDesc joint;
        joint.type = cyphys::JointType::Point;
        joint.bodyA = hook;
        joint.bodyB = weight;
        joint.localFrameB.translation = -arm;
        (void)joints.createJoint(joint);

        double before = arm.x;
        double first = 0.0;
        double last = 0.0;
        double widest = 0.0;
        int swings = -1;
        for (int i = 0; i < 1200; ++i) {
            world.step(kDt);
            const double x = world.getBodyTransform(weight).translation.x;
            if (before > 0.0 && x <= 0.0) { // when it went through the lowest point, between two steps
                last = (i + before / (before - x)) * kDt;
                first = (swings < 0) ? last : first;
                ++swings;
            }
            before = x;
            widest = (i > 1000) ? std::max(widest, x) : widest;
        }
        const double a2 = static_cast<double>(amplitude) * amplitude;
        const double period = 2.0 * cyskalyr::kPi * std::sqrt(length / cyphys::kStandardGravity) * (1.0 + a2 / 16.0 + 11.0 * a2 * a2 / 3072.0);
        CHECK(swings >= 5);
        CHECK(std::abs((last - first) / swings / period - 1.0) < 0.005);
        CHECK(std::abs(widest / arm.x - 1.0) < 0.01);
    }
}

/// Crates stacked on a lift go up, stop and come down with it; one on a turntable turns with it.
void crateOnLiftAndTurntable() {
    {
        PhysicsWorld world(config());
        const BodyId lift = add(world, MotionType::Kinematic, box(150, 150, 10), at(0, 0, -10));
        const BodyId lower = add(world, MotionType::Dynamic, box(25, 25, 25), at(60, 0, 25), 20.0f);
        const BodyId upper = add(world, MotionType::Dynamic, box(25, 25, 25), at(60, 0, 75), 20.0f);
        double furthest = 0.0;
        for (int i = 0; i <= 480; ++i) { // up to 200 cm/s and back to rest in 4 s, then the same downwards
            world.setBodyLinearVelocity(lift, {0.0f, 0.0f, 200.0f * std::sin(static_cast<float>(i) * (2.0f * cyskalyr::kPi / 480.0f))});
            world.step(kDt);
            furthest = std::max(furthest, std::abs(height(world, lower) - height(world, lift) - 35.0));
            CHECK(std::abs(height(world, upper) - height(world, lower) - 50.0) < 0.25);
        }
        CHECK(furthest < 0.1);
        world.setBodyLinearVelocity(lift, Vec3::zero());
        run(world, 60);
        CHECK(std::abs(height(world, lower) - height(world, lift) - 35.0) < 0.1);
        const auto end = world.getBodyTransform(upper).translation;
        CHECK(std::hypot(end.x - 60.0, end.y) < 1.0);
        CHECK(world.isBodySleeping(upper));
    }
    {
        PhysicsWorld world(config());
        const BodyId table = add(world, MotionType::Kinematic, box(150, 150, 10), at(0, 0, -10));
        const BodyId crate = add(world, MotionType::Dynamic, box(25, 25, 25), at(60, 0, 25), 20.0f);
        world.setBodyAngularVelocity(table, {0.0f, 0.0f, 0.5f});
        run(world, 240);
        const auto tf = world.getBodyTransform(crate);
        CHECK(std::abs(std::atan2(tf.translation.y, tf.translation.x) - 2.0) < 0.05); // radians
        CHECK(std::abs(2.0f * std::atan2(tf.rotation.z, tf.rotation.w) - 2.0f) < 0.05f);
        CHECK(std::abs(std::hypot(tf.translation.x, tf.translation.y) - 60.0) < 2.0);
    }
}

/// A load held out by a hinge whose axis turns with its crane: nothing makes it turn about that axis. The hinge kept
/// its impulse as the axis was a step before: what then lay along the axis stayed there for good, and the load spun up
/// to tens of turns per second.
void hingeWhoseAxisTurns() {
    for (const float turn : {1.0f, 3.0f}) {
        PhysicsWorld world(config());
        cyphys::JointManager joints(world);
        const BodyId crane = add(world, MotionType::Kinematic, box(20, 20, 20), at(0, 0, 500));
        const BodyId load = add(world, MotionType::Dynamic, box(20, 20, 20), at(60, 0, 500), 20.0f);
        cyphys::JointDesc hinge; // about +X, along the arm
        hinge.type = cyphys::JointType::Hinge;
        hinge.bodyA = crane;
        hinge.bodyB = load;
        hinge.localFrameA.translation = {30.0f, 0.0f, 0.0f};
        hinge.localFrameB.translation = {-30.0f, 0.0f, 0.0f};
        (void)joints.createJoint(hinge);
        run(world, 30);
        world.setBodyAngularVelocity(crane, {0.0f, 0.0f, turn});
        float fastest = 0.0f;
        for (int i = 0; i < 240; ++i) {
            world.step(kDt);
            const Vec3 axis = cyskalyr::rotate(world.getBodyTransform(crane).rotation, Vec3::unitX());
            fastest = std::max(fastest, std::abs(cyskalyr::dot(world.getBodyAngularVelocity(load), axis)));
        }
        CHECK(fastest < 0.2f);
    }
}

/// An arm of two parts let go at rest on a shoulder that does not move, nothing braking it: it swings against the limits
/// of its shoulder and never has more energy than it began with, nor gains any once the first knocks are over. Limits
/// pushed about an axis their angle does not turn about gave it some at every step: it swung for ever, or flew round.
void limbOnItsLimits() {
    using cyphys::AxisMotion;
    using cyphys::JointDesc;
    using cyphys::JointType;
    constexpr float kFree = 3.1f;
    struct Shoulder {
        JointType type;
        AxisMotion motion[3]; // SixDof: twist, then the two swings
        float twist, swingY, swingZ;
    };
    constexpr AxisMotion L = AxisMotion::Limited;
    constexpr AxisMotion X = AxisMotion::Locked;
    constexpr AxisMotion F = AxisMotion::Free;
    const Shoulder shoulders[] = {
        {JointType::ConeTwist, {L, L, L}, 0.5f, 1.0f, 1.0f},
        {JointType::ConeTwist, {L, L, L}, 0.5f, kFree, kFree}, // the twist alone, up to an arm turned right round
        {JointType::ConeTwist, {L, L, L}, 0.5f, 0.3f, 1.2f},
        {JointType::ConeTwist, {L, L, L}, 0.5f, 2.0f, 0.5f},
        {JointType::SixDof, {L, L, L}, 0.5f, 1.0f, 1.0f},
        {JointType::SixDof, {X, F, F}, 0.0f, 0.0f, 0.0f},
        {JointType::SixDof, {F, X, F}, 0.0f, 0.0f, 0.0f},
    };
    // Along Z as the capsules are; the axis of a shoulder or of an elbow is the X of its frames.
    const Quat along = Quat::fromAxisAngle(Vec3::unitY(), -0.5f * cyskalyr::kPi);
    for (const Shoulder& shoulder : shoulders) {
        for (int start = 0; start < 12; ++start) {
            PhysicsWorld world(config());
            cyphys::JointManager joints(world);
            const float k = static_cast<float>(start);
            const Quat turn = Quat::fromAxisAngle(cyskalyr::normalize(Vec3{std::sin(1.0f + k), std::cos(2.0f * k), std::sin(3.0f * k)}), 0.3f + 0.25f * k);
            const BodyId anchor = add(world, MotionType::Static, box(5, 5, 5), at(0, 0, 0, turn));
            BodyId arm[2];
            for (int part = 0; part < 2; ++part) {
                const Vec3 centre = cyskalyr::rotate(turn, Vec3{0.0f, 0.0f, 16.0f + 32.0f * static_cast<float>(part)});
                BodyDesc d = bodyDesc(MotionType::Dynamic, std::make_shared<cyphys::CapsuleShape>(6.0f, 10.0f), at(centre.x, centre.y, centre.z, turn), 2.0f);
                d.linearDamping = 0.0f;
                d.angularDamping = 0.0f;
                arm[part] = world.createBody(d);
            }
            JointDesc joint;
            joint.type = shoulder.type;
            joint.bodyA = anchor;
            joint.bodyB = arm[0];
            joint.localFrameA.rotation = joint.localFrameB.rotation = along;
            joint.localFrameB.translation = {0.0f, 0.0f, -16.0f};
            joint.collideConnected = false;
            joint.twistLowerLimit = -shoulder.twist;
            joint.twistUpperLimit = shoulder.twist;
            joint.swingLimitY = shoulder.swingY;
            joint.swingLimitZ = shoulder.swingZ;
            const float limits[3] = {shoulder.twist, shoulder.swingY, shoulder.swingZ};
            for (int axis = 0; axis < 3; ++axis) {
                joint.linearAxes[axis].motion = X;
                joint.angularAxes[axis].motion = shoulder.motion[axis];
                joint.angularAxes[axis].lowerLimit = -limits[axis];
                joint.angularAxes[axis].upperLimit = limits[axis];
            }
            CHECK(joints.isValid(joints.createJoint(joint)));
            JointDesc elbow; // across the arm
            elbow.type = JointType::Hinge;
            elbow.bodyA = arm[0];
            elbow.bodyB = arm[1];
            elbow.localFrameA.translation = {0.0f, 0.0f, 16.0f};
            elbow.localFrameB.translation = {0.0f, 0.0f, -16.0f};
            elbow.collideConnected = false;
            elbow.enableLimits = true;
            elbow.lowerLimit = -1.2f;
            elbow.upperLimit = 1.2f;
            (void)joints.createJoint(elbow);

            // In cm: how high it would lift the arm.
            const auto energy = [&] {
                double e = 0.0;
                for (const BodyId part : arm) {
                    const Vec3 v = world.getBodyLinearVelocity(part);
                    const Vec3 w = world.getBodyAngularVelocity(part);
                    const auto inertia = cyskalyr::inverse(std::as_const(world).bodies().worldInvInertia[part.index]);
                    e += 0.5 * static_cast<double>(cyskalyr::dot(v, v) + cyskalyr::dot(w, inertia * w) / 2.0f) / 981.0 + height(world, part);
                }
                return 0.5 * e;
            };
            const double first = energy();
            // The highest of three periods, each longer than a swing: a soft limit gives back what pressed it.
            double most[3] = {first, first - 1e6, first - 1e6};
            for (int i = 0; i < 1500; ++i) {
                world.step(kDt);
                double& period = most[i < 300 ? 0 : (i < 900 ? 1 : 2)];
                period = std::max(period, energy());
            }
            CHECK(most[0] < first + 0.5);
            CHECK(most[1] < first + 0.5);
            CHECK(most[2] < most[1] + 0.5);
        }
    }
}

/// The friction of a joint: a rod held out by its end stays there when the friction is more than its weight at that arm,
/// and falls when it is less. Limp ragdolls had none: an arm that did not reach the floor swung like a pendulum.
void jointFriction() {
    for (const cyphys::JointType type : {cyphys::JointType::Hinge, cyphys::JointType::ConeTwist}) {
        for (const float share : {0.0f, 0.8f, 1.2f}) {
            PhysicsWorld world(config());
            cyphys::JointManager joints(world);
            const BodyId anchor = add(world, MotionType::Static, box(5, 5, 5), at(0, 0, 500));
            const BodyId rod = add(world, MotionType::Dynamic, box(30, 3, 3), at(40, 0, 500), 4.0f);
            cyphys::JointDesc joint;
            joint.type = type;
            joint.bodyA = anchor;
            joint.bodyB = rod;
            joint.localFrameA.translation = {10.0f, 0.0f, 0.0f};
            joint.localFrameB.translation = {-30.0f, 0.0f, 0.0f};
            if (type == cyphys::JointType::Hinge) { // across the rod
                joint.localFrameA.rotation = joint.localFrameB.rotation = Quat::fromAxisAngle(Vec3::unitZ(), 0.5f * cyskalyr::kPi);
            }
            joint.swingLimitY = joint.swingLimitZ = 1.4f;
            joint.frictionTorque = share * 4.0f * 981.0f * 30.0f;
            (void)joints.createJoint(joint);
            run(world, 120);
            CHECK((height(world, rod) > 499.0) == (share > 1.0f));
            CHECK(share < 1.0f || world.isBodySleeping(rod));
        }
    }
}

/// The limp arm of a character whose body follows its animation: it falls, swings and comes to rest.
void limpArmOfCharacter() {
    PhysicsWorld world(config());
    cyphys::JointManager joints(world);
    cyphys::SkeletalPhysicsAsset asset;
    asset.bones.resize(2);
    asset.bones[0].shape = box(15, 15, 30);
    asset.bones[0].bindWorldTransform = at(0, 0, 150);
    asset.bones[1].shape = std::make_shared<cyphys::CapsuleShape>(6.0f, 20.0f);
    asset.bones[1].parentIndex = 0;
    asset.bones[1].bindWorldTransform = at(0, 50, 170, Quat::fromAxisAngle(Vec3::unitX(), 0.5f * cyskalyr::kPi)); // held out
    asset.bones[1].jointType = cyphys::JointType::Hinge;
    asset.bones[1].twistLower = -3.0f;
    asset.bones[1].twistUpper = 3.0f;
    const cyskalyr::RigidTransform shoulder{{0.0f, 22.0f, 20.0f}, Quat::identity()}; // in the frame of the body
    asset.bones[1].parentAnchor = shoulder;
    asset.bones[1].childAnchor = cyskalyr::relativeTo(shoulder, cyskalyr::RigidTransform{{0.0f, 50.0f, 20.0f}, Quat::fromAxisAngle(Vec3::unitX(), 0.5f * cyskalyr::kPi)});
    cyphys::SkeletalPhysicsInstance character(world, joints);
    CHECK(character.instantiate(asset));
    character.setBranchMode(1, cyphys::SkeletalBodyMode::Dynamic);
    run(world, 900);
    CHECK(world.isBodySleeping(character.boneBody(1)));
    CHECK(height(world, character.boneBody(1)) < 150.0); // it hangs
}

/// Limp ragdolls dropped on the floor lie still and sleep, whatever they fall like.
void limpRagdollsRest() {
    for (int fall = 0; fall < 16; ++fall) {
        PhysicsWorld world(config());
        cyphys::JointManager joints(world);
        (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
        const float k = static_cast<float>(fall);
        const Quat turn = Quat::fromAxisAngle(Vec3::unitZ(), k) * Quat::fromAxisAngle(Vec3::unitX(), 0.4f * std::sin(2.0f * k))
            * Quat::fromAxisAngle(Vec3::unitY(), 0.4f * std::cos(3.0f * k));
        std::vector<cyphys::RagdollBoneDesc> bones;
        std::vector<cyskalyr::RigidTransform> stand; // before the turn
        // A bone at `centre`, joined to `parent` at `anchor`, its joint about `axis`.
        const auto bone = [&](int parent, ShapePtr shape, float mass, Vec3 centre, Quat rotation, Vec3 anchor, Vec3 axis, bool hinge, float swing, float twist) {
            cyphys::RagdollBoneDesc d;
            d.parentIndex = parent;
            d.shape = std::move(shape);
            d.mass = mass;
            const Vec3 c = cyskalyr::rotate(turn, centre);
            d.initialTransform = at(c.x, c.y, c.z + 60.0f, turn * rotation);
            if (parent >= 0) {
                const cyskalyr::RigidTransform frame{anchor, Quat::fromTo(Vec3::unitX(), axis)};
                d.parentAnchor = cyskalyr::relativeTo(frame, stand[static_cast<size_t>(parent)]);
                d.childAnchor = cyskalyr::relativeTo(frame, cyskalyr::RigidTransform{centre, rotation});
            }
            d.jointType = hinge ? cyphys::JointType::Hinge : cyphys::JointType::ConeTwist;
            d.swingLimitY = d.swingLimitZ = swing;
            d.twistLower = -twist;
            d.twistUpper = twist;
            bones.push_back(d);
            stand.push_back({centre, rotation});
            return static_cast<int>(bones.size()) - 1;
        };
        const auto capsule = [](float radius, float half) { return std::make_shared<cyphys::CapsuleShape>(radius, half); };
        const Quat up = Quat::identity();
        const Quat aside = Quat::fromAxisAngle(Vec3::unitX(), 0.5f * cyskalyr::kPi);
        const int pelvis = bone(-1, box(15, 20, 12), 12.0f, {0, 0, 100}, up, {}, {}, false, 0.0f, 0.0f);
        const int torso = bone(pelvis, box(14, 22, 25), 25.0f, {0, 0, 137}, up, {0, 0, 112}, {0, 0, 1}, false, 0.5f, 0.4f);
        (void)bone(torso, std::make_shared<cyphys::SphereShape>(12.0f), 5.0f, {0, 0, 177}, up, {0, 0, 163}, {0, 0, 1}, false, 0.6f, 0.6f);
        for (const float s : {1.0f, -1.0f}) {
            const int arm = bone(torso, capsule(6, 10), 2.5f, {0, 40 * s, 155}, aside, {0, 24 * s, 155}, {0, s, 0}, false, 1.0f, 0.5f);
            (void)bone(arm, capsule(6, 10), 2.0f, {0, 72 * s, 155}, aside, {0, 56 * s, 155}, {0, 0, 1}, true, 0.0f, 1.2f);
            const int thigh = bone(pelvis, capsule(8, 14), 8.0f, {0, 10 * s, 66}, up, {0, 10 * s, 88}, {0, 0, -1}, false, 0.8f, 0.3f);
            (void)bone(thigh, capsule(7, 15), 5.0f, {0, 10 * s, 22}, up, {0, 10 * s, 44}, {0, 1, 0}, true, 0.0f, 1.2f);
        }
        cyphys::Ragdoll ragdoll(world, joints);
        CHECK(ragdoll.build(bones));
        ragdoll.setMotorsEnabled(false);
        run(world, 900);
        CHECK(world.isBodySleeping(ragdoll.boneBody(0)));
        CHECK(ragdoll.boneTransform(1).translation.z < 60.0); // lying, not held up by its joints
    }
}

/// What a kinematic body carries, pushes or holds stays against it at any speed: its motion of a step was counted twice,
/// once in the pose the contacts and the joints started from and once in its speed. A crate floated 2.4 cm above a lift
/// going up at 200 cm/s and sank in it on the way down, and a load hung 3 cm ahead of its crane.
void heldByWhatMoves() {
    for (const float speed : {50.0f, 200.0f, 1000.0f, -200.0f, -400.0f}) {
        for (const int side : {1, 12}) { // one island per crate, then one large island for the crates side by side
            PhysicsWorld world(config());
            const BodyId lift = add(world, MotionType::Kinematic, box(1000, 1000, 10), at(0, 0, -10));
            std::vector<BodyId> crates;
            for (int i = 0; i < side * side; ++i) {
                crates.push_back(add(world, MotionType::Dynamic, box(25, 25, 25), at(50 * (i % side), 50 * (i / side), 25), 20.0f));
            }
            double furthest = 0.0;
            for (int i = 0; i < 180; ++i) { // full speed after 1 s
                world.setBodyLinearVelocity(lift, {0.0f, 0.0f, speed * std::min(static_cast<float>(i) / 60.0f, 1.0f)});
                world.step(kDt);
                for (const BodyId crate : crates) {
                    furthest = std::max(furthest, std::abs(height(world, crate) - height(world, lift) - 35.0));
                }
            }
            // A lift that goes down faster than what falls leaves it behind; none does here.
            CHECK(furthest < 0.15);
        }
    }
    // A wall that comes at full speed on a crate and pushes it: it neither sinks into it when it reaches it, wherever
    // its steps fall, nor pushes it from afar.
    for (const float speed : {100.0f, 300.0f, 1000.0f}) {
        for (int offset = 0; offset < 8; ++offset) {
            PhysicsWorld world(config());
            (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
            const double start = -60.0 - static_cast<double>(speed * kDt) * offset / 8.0;
            const BodyId wall = add(world, MotionType::Kinematic, box(10, 200, 100), at(start, 0, 101));
            const BodyId crate = add(world, MotionType::Dynamic, box(25, 25, 25), at(0, 0, 25), 20.0f);
            world.setBodyLinearVelocity(wall, {speed, 0.0f, 0.0f});
            double gap = 0.0;
            double deepest = 0.0;
            for (int i = 0; i < 120; ++i) {
                world.step(kDt);
                gap = world.getBodyTransform(crate).translation.x - world.getBodyTransform(wall).translation.x - 35.0;
                deepest = std::max(deepest, -gap);
                CHECK(gap < 0.15 || std::abs(world.getBodyTransform(crate).translation.x) < 0.01);
            }
            CHECK(deepest < 0.1);
            CHECK(std::abs(gap) < 0.1);
            CHECK(std::abs(height(world, crate) - 25.0) < 0.1);
        }
    }
    { // a door that swings: the crate leaves along its face, and never sinks into it
        PhysicsWorld world(config());
        (void)add(world, MotionType::Static, box(5000, 5000, 50), at(0, 0, -50));
        std::vector<cyphys::SubShape> leaf(1); // on its hinge
        leaf[0].shape = box(100, 5, 100);
        leaf[0].localTransform.translation = {100.0f, 0.0f, 0.0f};
        const BodyId door = add(world, MotionType::Kinematic, std::make_shared<cyphys::CompoundShape>(leaf), at(0, 0, 101));
        const BodyId crate = add(world, MotionType::Dynamic, box(20, 20, 20), at(130, 80, 20), 20.0f);
        world.setBodyAngularVelocity(door, {0.0f, 0.0f, 4.0f});
        double deepest = 0.0;
        for (int i = 0; i < 40; ++i) {
            world.step(kDt);
            const auto from = world.getBodyTransform(door);
            for (int corner = 0; corner < 4; ++corner) {
                const Vec3 at4{(corner & 1) != 0 ? 20.0f : -20.0f, (corner & 2) != 0 ? 20.0f : -20.0f, 0.0f};
                const Vec3 seen = cyskalyr::rotate(cyskalyr::conjugate(from.rotation),
                                                   Vec3(cyskalyr::transformPoint(world.getBodyTransform(crate), at4) - from.translation));
                if (seen.x > 0.0f && seen.x < 200.0f) deepest = std::max(deepest, 5.0 - static_cast<double>(seen.y));
            }
        }
        CHECK(world.getBodyTransform(crate).translation.x < 125.0); // it was hit
        CHECK(deepest < 1.0);
    }
    for (const cyphys::JointType type : {cyphys::JointType::Point, cyphys::JointType::Fixed, cyphys::JointType::Hinge}) {
        for (const int loads : {1, 160}) { // alone, then hung with others: one large island
            PhysicsWorld world(config());
            cyphys::JointManager joints(world);
            const BodyId crane = add(world, MotionType::Kinematic, box(20, 20, 20), at(0, 0, 500));
            std::vector<BodyId> hung;
            for (int i = 0; i < loads; ++i) {
                hung.push_back(add(world, MotionType::Dynamic, box(20, 20, 20), at(60, 0, 500 + 41 * i), 20.0f));
                cyphys::JointDesc joint;
                joint.type = type;
                joint.bodyA = crane;
                joint.bodyB = hung.back();
                joint.localFrameA.translation = {30.0f, 0.0f, 41.0f * static_cast<float>(i)};
                joint.localFrameB.translation = {-30.0f, 0.0f, 0.0f};
                (void)joints.createJoint(joint);
                if (i > 0) { // and to one another, so that they make one island
                    cyphys::JointDesc link;
                    link.type = cyphys::JointType::Distance;
                    link.bodyA = hung[hung.size() - 2];
                    link.bodyB = hung.back();
                    link.maxDistance = 100.0f;
                    (void)joints.createJoint(link);
                }
            }
            double furthest = 0.0;
            for (int i = 0; i < 180; ++i) { // it goes up and across, turning, at full speed after 1 s
                const float share = std::min(static_cast<float>(i) / 60.0f, 1.0f);
                world.setBodyLinearVelocity(crane, Vec3{200.0f, 100.0f, 300.0f} * share);
                world.setBodyAngularVelocity(crane, {0.0f, 0.0f, 2.0f * share});
                world.step(kDt);
                const auto from = world.getBodyTransform(crane);
                for (size_t k = 0; k < hung.size(); ++k) {
                    const auto a = cyskalyr::transformPoint(from, Vec3{30.0f, 0.0f, 41.0f * static_cast<float>(k)});
                    const auto b = cyskalyr::transformPoint(world.getBodyTransform(hung[k]), Vec3{-30.0f, 0.0f, 0.0f});
                    furthest = std::max(furthest, static_cast<double>(cyskalyr::length(Vec3(b - a))));
                }
            }
            CHECK(furthest < 0.25);
        }
    }
}

/// All kinds of objects poured into a bowl stay in it, and come to rest. Not always asleep after 20 s: they make one
/// island, and a single drum that rocks on two others keeps it awake (about one pour in three).
void bowlOfObjects() {
    constexpr float kCurve = 0.0012f; // the bowl is z = kCurve (x^2 + y^2), 9.6 m wide
    cyphys::cook::MeshInput mesh;
    const uint32_t cells = 24;
    for (uint32_t y = 0; y <= cells; ++y) {
        for (uint32_t x = 0; x <= cells; ++x) {
            const float px = (static_cast<float>(x) - 12.0f) * 40.0f;
            const float py = (static_cast<float>(y) - 12.0f) * 40.0f;
            mesh.vertices.push_back({px, py, kCurve * (px * px + py * py)});
        }
    }
    for (uint32_t y = 0; y < cells; ++y) {
        for (uint32_t x = 0; x < cells; ++x) {
            const uint32_t v = y * (cells + 1) + x;
            const uint32_t row = cells + 1;
            mesh.indices.insert(mesh.indices.end(), {v, v + 1, v + row + 1, v, v + row + 1, v + row});
        }
    }
    PhysicsWorld world(config(4));
    (void)add(world, MotionType::Static, cooked(mesh), at(0, 0, 0));
    const ShapePtr shapes[] = {
        box(15, 15, 15),
        std::make_shared<cyphys::SphereShape>(14.0f),
        std::make_shared<cyphys::CapsuleShape>(10.0f, 16.0f),
        std::make_shared<cyphys::CylinderShape>(14.0f, 18.0f),
        hullBox({-10, -20, 0}, {10, 20, 14}),
    };
    std::vector<BodyId> objects;
    for (int i = 0; i < 150; ++i) {
        objects.push_back(add(world, MotionType::Dynamic, shapes[i % 5], at(-90 + 45 * (i % 5), -90 + 45 * (i / 5 % 5), 80 + 45 * (i / 25)), 5.0f));
    }
    run(world, 1140);
    std::vector<cyskalyr::DVec3> before;
    for (const BodyId id : objects) {
        before.push_back(world.getBodyTransform(id).translation);
    }
    run(world, 60);
    int still = 0;
    for (size_t i = 0; i < objects.size(); ++i) {
        const auto p = world.getBodyTransform(objects[i]).translation;
        CHECK(std::hypot(p.x, p.y) < 480.0);
        CHECK(p.z > kCurve * (p.x * p.x + p.y * p.y) - 2.0); // the centre, or the base of the last shape
        still += cyskalyr::length(p - before[i]) < 0.1 ? 1 : 0;
    }
    CHECK(still >= 140);
}

/// A footbridge of planks tied at their corners carries people from one bank to the other.
void footbridge() {
    constexpr int kPlanks = 12;
    PhysicsWorld world(config());
    cyphys::JointManager joints(world);
    BodyId before = add(world, MotionType::Static, box(50, 60, 5), at(-50, 0, 0));
    std::vector<BodyId> planks;
    for (int i = 0; i <= kPlanks; ++i) {
        const bool bank = i == kPlanks;
        const BodyId next = bank ? add(world, MotionType::Static, box(50, 60, 5), at(40.0 * kPlanks + 40.0, 0, 0))
                                 : add(world, MotionType::Dynamic, box(19, 60, 3), at(20 + 40.0 * i, 0, 0), 15.0f);
        for (const float side : {-50.0f, 50.0f}) {
            cyphys::JointDesc rope;
            rope.type = cyphys::JointType::Point;
            rope.bodyA = before;
            rope.bodyB = next;
            rope.localFrameA.translation = {i == 0 ? 50.0f : 20.0f, side, 0.0f};
            rope.localFrameB.translation = {bank ? -50.0f : -20.0f, side, 0.0f};
            (void)joints.createJoint(rope);
        }
        if (!bank) {
            planks.push_back(next);
        }
        before = next;
    }
    run(world, 120);
    std::vector<BodyId> people;
    for (int i = 0; i < 4; ++i) {
        people.push_back(add(world, MotionType::Dynamic, box(15, 15, 30), at(150 + 60 * i, 0, 35), 60.0f));
    }
    run(world, 900);
    for (int i = 1; i < kPlanks; ++i) {
        const auto a = cyskalyr::transformPoint(world.getBodyTransform(planks[static_cast<size_t>(i) - 1]), Vec3{20, 0, 0});
        const auto b = cyskalyr::transformPoint(world.getBodyTransform(planks[static_cast<size_t>(i)]), Vec3{-20, 0, 0});
        CHECK(cyskalyr::length(Vec3(a - b)) < 4.0f); // 240 kg on planks of 15 kg: the ropes give
    }
    for (const BodyId id : people) {
        CHECK(height(world, id) > -100.0);
        CHECK(std::abs(world.getBodyTransform(id).translation.y) < 5.0);
        CHECK(world.isBodySleeping(id));
    }
}

/// A terrain with a pit 4 m wide over a cellar: what is on the ground stays there, what comes over the pit falls in it,
/// and what is in the cellar is not taken for something sunk in the ground.
void terrainWithPit() {
    using cyphys::HeightFieldShape;
    constexpr uint32_t kCells = 20; // of 1 m
    constexpr uint16_t kGrass = 3;
    constexpr uint16_t kGravel = 8;
    std::vector<uint16_t> cells(kCells * kCells, kGrass);
    for (uint32_t y = 0; y < kCells; ++y) {
        for (uint32_t x = 0; x < kCells; ++x) {
            if (x >= 8 && x < 12 && y >= 8 && y < 12) {
                cells[y * kCells + x] = HeightFieldShape::kHole;
            } else if (x >= 12) {
                cells[y * kCells + x] = kGravel;
            }
        }
    }
    const ShapePtr terrain = std::make_shared<HeightFieldShape>(kCells + 1, kCells + 1, 100.0f, 100.0f, std::vector<float>((kCells + 1) * (kCells + 1), 0.0f), cells);
    const auto addGround = [&](PhysicsWorld& world) {
        BodyDesc d = bodyDesc(MotionType::Static, terrain, at(-1000, -1000, 0));
        d.material.friction = 0.5f;
        (void)world.createBody(d);
        (void)add(world, MotionType::Static, box(1000, 1000, 10), at(0, 0, -410)); // the floor of the cellar, at -400
    };
    {
        PhysicsWorld world(config());
        addGround(world);
        const ShapePtr shapes[] = {
            box(25, 25, 25),
            std::make_shared<cyphys::SphereShape>(25.0f),
            std::make_shared<cyphys::CylinderShape>(25.0f, 25.0f),
            hullBox({-25, -25, -25}, {25, 25, 25}),
        };
        std::vector<BodyId> over;
        std::vector<BodyId> beside;
        std::vector<BodyId> inside;
        for (int i = 0; i < 4; ++i) {
            over.push_back(add(world, MotionType::Dynamic, shapes[i], at(-120 + 80 * i, 10, 60), 20.0f));
            beside.push_back(add(world, MotionType::Dynamic, shapes[i], at(-230, -120 + 80 * i, 25.5), 20.0f)); // 30 cm from the edge
            inside.push_back(add(world, MotionType::Dynamic, shapes[i], at(400 + 80 * i, 10, -374), 20.0f)); // under the grass
        }
        const BodyId cover = add(world, MotionType::Dynamic, box(230, 60, 5), at(0, 300, 5.5), 60.0f); // beside the pit
        const BodyId bridge = add(world, MotionType::Dynamic, box(230, 15, 5), at(0, -180, 5.5), 60.0f); // across it
        run(world, 240);
        for (int i = 0; i < 4; ++i) {
            CHECK(std::abs(height(world, over[static_cast<size_t>(i)]) + 375.0) < 0.5);
            CHECK(std::abs(height(world, beside[static_cast<size_t>(i)]) - 25.0) < 0.5);
            CHECK(std::abs(height(world, inside[static_cast<size_t>(i)]) + 375.0) < 0.5);
        }
        CHECK(std::abs(height(world, cover) - 5.0) < 0.5);
        CHECK(std::abs(height(world, bridge) - 5.0) < 0.5);
    }
    {
        // A crate slides past the pit, its side 5 cm from it, without catching the edge.
        PhysicsWorld world(config());
        addGround(world);
        BodyDesc d = bodyDesc(MotionType::Dynamic, box(25, 25, 25), at(-600, -230, 25), 20.0f);
        d.material.friction = 0.0f;
        d.linearDamping = 0.0f;
        d.linearVelocity = {600, 0, 0};
        const BodyId crate = world.createBody(d);
        run(world, 120);
        CHECK(std::abs(world.getBodyTransform(crate).translation.x - 600.0) < 2.0);
        CHECK(std::abs(world.getBodyTransform(crate).translation.y + 230.0) < 0.5);
        CHECK(std::abs(height(world, crate) - 25.0) < 0.2);
    }
    {
        // Somebody walks on the grass, then on the gravel, and into the pit.
        PhysicsWorld world(config());
        addGround(world);
        cyphys::CharacterController walker(world, {-300, 500, 110});
        const auto walk = [&](const Vec3& velocity, int steps) {
            for (int i = 0; i < steps; ++i) {
                walker.update(velocity, kDt);
                world.step(kDt);
            }
        };
        walk({0, 0, 0}, 60);
        CHECK(walker.isGrounded() && walker.groundMaterialSlot() == kGrass);
        walk({300, 0, 0}, 60);
        CHECK(walker.isGrounded() && walker.groundMaterialSlot() == kGrass);
        walk({300, 0, 0}, 120);
        CHECK(walker.isGrounded() && walker.groundMaterialSlot() == kGravel);
        const double standing = walker.position().z;
        walk({-300, -300, 0}, 90);
        walk({0, 0, 0}, 120);
        CHECK(walker.isGrounded() && std::abs(walker.position().z - standing + 400.0) < 1.0);
        CHECK(walker.groundMaterialSlot() == 0); // the floor is a box
    }
    {
        // A cloth falls through the pit, another lands on the grass, and one hangs in the cellar.
        PhysicsWorld world(config());
        addGround(world);
        struct Cloth { cyskalyr::DVec3 corner; double end; };
        for (const Cloth& c : {Cloth{{-40, -40, 50}, -400}, Cloth{{-640, -40, 50}, 0}, Cloth{{560, -40, -300}, -400}}) {
            cyphys::XpbdSoftBody cloth(c.corner);
            cloth.buildClothGrid(9, 9, 10.0f, 0.05f, 0.0f, 1e-4f, false);
            for (int i = 0; i < 120; ++i) {
                cloth.step(world, kDt);
                world.step(kDt);
            }
            for (size_t i = 0; i < cloth.particles().size(); ++i) {
                CHECK(std::abs(cloth.particleWorldPosition(i).z - c.end - 4.0) < 2.0); // it is 4 cm thick
            }
        }
    }
}

/// A script takes an object by making it kinematic, or fixes it, and lets go of it: it weighs what it did. So does it
/// after a ride in a moving frame.
void objectTakenAndReleased() {
    PhysicsWorld world(config());
    const auto massOf = [](const PhysicsWorld& w, BodyId id) {
        const float inverse = w.bodies().invMass[id.index];
        return inverse > 0.0f ? 1.0f / inverse : 0.0f;
    };
    const BodyId given = add(world, MotionType::Dynamic, box(40, 40, 40), at(0, 0, 100), 80.0f);
    BodyDesc d = bodyDesc(MotionType::Dynamic, box(40, 40, 40), at(200, 0, 100));
    d.material.density = 2.0e-4f; // 200 kg/m^3: 102.4 kg
    const BodyId dense = world.createBody(d);
    const cyskalyr::Mat3 inertia = std::as_const(world).bodies().localInvInertia[given.index];
    for (const MotionType held : {MotionType::Kinematic, MotionType::Static}) {
        for (const BodyId id : {given, dense}) {
            world.setBodyMotionType(id, held);
            CHECK(massOf(world, id) == 0.0f);
            run(world, 5);
            world.setBodyMotionType(id, MotionType::Dynamic);
        }
        CHECK(std::abs(massOf(world, given) - 80.0f) < 1e-3f);
        CHECK(std::abs(massOf(world, dense) - 102.4f) < 1e-3f);
        CHECK(std::as_const(world).bodies().localInvInertia[given.index].c0.x == inertia.c0.x);
    }
    // A mass given later replaces the first one, for good.
    world.setBodyMotionType(given, MotionType::Dynamic, 30.0f);
    world.setBodyMotionType(given, MotionType::Kinematic);
    world.setBodyMotionType(given, MotionType::Dynamic);
    CHECK(std::abs(massOf(world, given) - 30.0f) < 1e-3f);

    // Into a ship while it is held, released there, held again, out of the ship, released.
    cyphys::LocalPhysicsGrid ship;
    world.setBodyMotionType(given, MotionType::Kinematic);
    const BodyId aboard = ship.transferBodyFromWorld(given, world);
    ship.localWorld().setBodyMotionType(aboard, MotionType::Dynamic);
    CHECK(std::abs(massOf(ship.localWorld(), aboard) - 30.0f) < 1e-3f);
    ship.localWorld().setBodyMotionType(aboard, MotionType::Kinematic);
    const BodyId back = ship.transferBodyToWorld(aboard, world);
    world.setBodyMotionType(back, MotionType::Dynamic);
    CHECK(std::abs(massOf(world, back) - 30.0f) < 1e-3f);

    // The slot of a heavy body does not make the next one heavy.
    world.destroyBody(back);
    const BodyId next = add(world, MotionType::Kinematic, box(50, 50, 50), at(0, 0, 100));
    CHECK(next.index == back.index);
    world.setBodyMotionType(next, MotionType::Dynamic);
    CHECK(std::abs(massOf(world, next) - 1.0f) < 1e-3f); // of the default density
}

/// What stands on something that turns turns with it: a character, whatever its place, a crate and a cloth. The
/// character neither drifts outwards nor falls through what tilts, and still walks where it is told.
void standingOnWhatTurns() {
    constexpr float kSpin = 0.5f; // rad/s
    const auto turned = [](const cyskalyr::DVec3& p) {
        const double angle = std::atan2(p.y, p.x);
        return angle < -0.1 ? angle + 2.0 * cyskalyr::kPi : angle;
    };
    for (const bool mesh : {false, true}) {
        PhysicsWorld world(config());
        const ShapePtr top = mesh ? gridMesh(20, 50.0f, 20.0f) : ShapePtr(std::make_shared<cyphys::CylinderShape>(500.0f, 20.0f));
        const BodyId table = add(world, MotionType::Kinematic, top, at(0, 0, -20));
        world.setBodyAngularVelocity(table, {0, 0, kSpin});
        const BodyId crate = add(world, MotionType::Dynamic, box(20, 20, 20), at(200, 0, 20), 20.0f);
        cyphys::CharacterController near(world, {100, 0, 92});
        cyphys::CharacterController far(world, {400, 0, 92});
        cyphys::XpbdSoftBody cloth({280, -20, 4});
        cloth.buildClothGrid(5, 5, 10.0f, 0.05f, 0.0f, 1e-4f, false);
        near.update({}, kDt); // to find the ground
        far.update({}, kDt);
        run(world, 1);
        const double before = turned(world.getBodyTransform(crate).translation);
        for (int i = 0; i < 600; ++i) { // 10 s: 5 rad
            near.update({}, kDt);
            far.update({}, kDt);
            cloth.step(world, kDt);
            world.step(kDt);
        }
        CHECK(std::abs(turned(near.position()) - 5.0) < 0.02);
        CHECK(std::abs(turned(far.position()) - 5.0) < 0.02);
        CHECK(std::abs(std::hypot(near.position().x, near.position().y) - 100.0) < 0.5);
        CHECK(std::abs(std::hypot(far.position().x, far.position().y) - 400.0) < 0.5);
        CHECK(near.isGrounded() && far.isGrounded());
        CHECK(std::abs(turned(world.getBodyTransform(crate).translation) - before - 5.0) < 0.1);
        CHECK(std::abs(turned(cloth.particleWorldPosition(12)) - 5.0) < 0.1);

        // Two seconds of walk along +X, on a table that turned 1 rad meanwhile.
        const cyskalyr::DVec3 start = near.position();
        cyskalyr::DVec3 expected = start;
        for (int i = 0; i < 120; ++i) {
            near.update({100, 0, 0}, kDt);
            world.step(kDt);
            const double c = std::cos(kSpin * kDt);
            const double s = std::sin(kSpin * kDt);
            expected = {c * expected.x - s * expected.y + 100.0 * kDt, s * expected.x + c * expected.y, 0.0};
        }
        CHECK(std::hypot(near.position().x - expected.x, near.position().y - expected.y) < 1.0);
    }
    {
        // A bridge that tips up, hinged 4 m away: the character goes up with it.
        PhysicsWorld world(config());
        const BodyId bridge = add(world, MotionType::Kinematic, box(500, 200, 10), at(0, 0, -10));
        cyphys::CharacterController walker(world, {400, 0, 92});
        walker.update({}, kDt);
        world.setBodyAngularVelocity(bridge, {0, -0.2f, 0}); // the end at +X goes up at 80 cm/s
        for (int i = 0; i < 120; ++i) {
            walker.update({}, kDt);
            world.step(kDt);
            CHECK(walker.isGrounded());
        }
        const auto feet = cyskalyr::inverseTransformPoint(world.getBodyTransform(bridge), walker.position() - cyskalyr::DVec3{0, 0, 90});
        CHECK(std::abs(feet.x - 400.0) < 10.0);
        CHECK(walker.position().z > 92.0 + 400.0 * std::sin(0.4) - 5.0);
    }
    {
        // A ball fast enough for the continuous detection, on the blade of a fan: it takes the speed of the blade there.
        PhysicsWorld world(config());
        world.setGravity(Vec3::zero());
        const BodyId blade = add(world, MotionType::Kinematic, box(10, 200, 50), at(0, 0, 0));
        world.setBodyAngularVelocity(blade, {0, 0, 5.0f}); // 500 cm/s towards the ball where it hits
        BodyDesc d = bodyDesc(MotionType::Dynamic, std::make_shared<cyphys::SphereShape>(5.0f), at(100, -100, 0), 0.5f);
        d.enableCcd = true;
        d.linearDamping = 0.0f;
        d.material.restitution = 0.8f;
        d.material.friction = 0.0f;
        d.linearVelocity = {-9000, 0, 0};
        const BodyId ball = world.createBody(d);
        run(world, 1);
        CHECK(std::abs(world.getBodyLinearVelocity(ball).x - (0.8f * 9500.0f + 500.0f)) < 50.0f);
    }
}

struct Scenario {
    const char* name;
    void (*run)();
};

const Scenario kScenarios[] = {
    {"recycled body on a box floor", [] { recycledBody(false); }},
    {"recycled body on a mesh floor", [] { recycledBody(true); }},
    {"box floor swapped under crates", [] { swappedFloor(false); }},
    {"mesh floor swapped under crates", [] { swappedFloor(true); }},
    {"slot recycled twice", slotRecycledTwice},
    {"heavy gates on a hinge", heavyGates},
    {"heavy gate held by its limit", heavyGateOnItsLimit},
    {"gate wide open", gateWideOpen},
    {"long poles held at one end", longPoles},
    {"log on two logs", logOnTwoLogs},
    {"pile of logs", pileOfLogs},
    {"crates sliding on a grid", slidingCrates},
    {"drums and capsules sliding", slidingDrums},
    {"crate and ball on a slope", crateAndBallOnSlope},
    {"ball bouncing", bouncingBall},
    {"pendulum", pendulum},
    {"crates on a lift and a turntable", crateOnLiftAndTurntable},
    {"hinge whose axis turns", hingeWhoseAxisTurns},
    {"limb on its limits", limbOnItsLimits},
    {"friction of a joint", jointFriction},
    {"limp arm of a character", limpArmOfCharacter},
    {"limp ragdolls rest", limpRagdollsRest},
    {"held by what moves", heldByWhatMoves},
    {"bowl of objects", bowlOfObjects},
    {"footbridge", footbridge},
    {"terrain with a pit", terrainWithPit},
    {"ball against a kerb", ballAgainstKerb},
    {"fall along a platform", fallAlongPlatform},
    {"standing drums", standingDrums},
    {"drum past the edge", drumPastTheEdge},
    {"pile of drums", pileOfDrums},
    {"sleeping crate taken by a script", crateTakenAsleep},
    {"object taken and released", objectTakenAndReleased},
    {"sleepers whose support goes", supportGoes},
    {"sleepers met by something new", newNeighbours},
    {"lamp asleep on its anchor", lampAsleep},
    {"lift through a trigger", liftThroughTrigger},
    {"cloth on what it should touch", clothTouches},
    {"through what only blocks the view", throughSightBlockers},
    {"walking into loose objects", walkingIntoObjects},
    {"standing on what turns", standingOnWhatTurns},
    {"car on a ferry", carOnFerry},
    {"car on a raft", carOnRaft},
    {"car on loose plates", carOnLoosePlates},
};

} // namespace

int main(int argc, char** argv) {
    int ran = 0;
    for (const Scenario& scenario : kScenarios) {
        if (argc > 1 && std::string_view(scenario.name).find(argv[1]) == std::string_view::npos) {
            continue;
        }
        gScenario = scenario.name;
        scenario.run();
        ++ran;
    }
    if (gFailures != 0 || ran == 0) {
        std::cerr << gFailures << " failure(s) in cyphys_scenario_regression\n";
        return 1;
    }
    std::cout << "[PASS] cyphys_scenario_regression (" << ran << " scenarios)\n";
    return 0;
}
