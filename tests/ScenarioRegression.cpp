// Ordinary game situations, run through the whole world: a body recycled between two steps, a floor swapped under
// crates, a pile of logs, a heavy door... Each scenario checks what a player would see (nothing falls through the
// floor, nothing keeps shaking), not the numbers of one version: a change of the solver must not break them.
//
// Without argument every scenario runs; with one, only the scenarios whose name contains it.

#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/world/PhysicsWorld.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string_view>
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
