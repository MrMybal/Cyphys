// Rays and sweeps against what the geometry says, for the cases a game meets and a small test scene does not: shots
// from far away, rays aimed at the seams of a level, long sweeps, compounds of many children.

#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/SceneQueries.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/world/PhysicsWorld.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <random>
#include <vector>

namespace {

using cyphys::BodyDesc;
using cyphys::BodyId;
using cyphys::PhysicsWorld;
using cyskalyr::DVec3;
using cyskalyr::Quat;
using cyskalyr::Vec3;
using ShapePtr = std::shared_ptr<const cyphys::Shape>;

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] QueryRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

/// std::uniform_real_distribution is not the same on every standard library; this is.
class Random {
public:
    explicit Random(uint32_t seed) : engine_(seed) {}
    double between(double lo, double hi) { return lo + (hi - lo) * (static_cast<double>(engine_()) / 4294967296.0); }

private:
    std::mt19937 engine_;
};

BodyId addStatic(PhysicsWorld& world, const ShapePtr& shape, const DVec3& position, const Quat& rotation = Quat::identity()) {
    BodyDesc d;
    d.motionType = cyphys::MotionType::Static;
    d.transform.translation = position;
    d.transform.rotation = rotation;
    if (shape->type() == cyphys::ShapeType::TriangleMesh || shape->type() == cyphys::ShapeType::HeightField) {
        d.complexShape = shape;
    } else {
        d.shape = shape;
    }
    return world.createBody(d);
}

cyphys::QueryFilter anyShape() {
    cyphys::QueryFilter filter;
    filter.complexity = cyphys::QueryComplexity::Any;
    return filter;
}

/// A flat floor of `cells` x `cells` squares of two triangles, facing up, centred on the origin.
ShapePtr gridMesh(int cells, float cell) {
    cyphys::cook::MeshInput mesh;
    for (int y = 0; y <= cells; ++y) {
        for (int x = 0; x <= cells; ++x) {
            mesh.vertices.push_back({static_cast<float>(x - cells / 2) * cell, static_cast<float>(y - cells / 2) * cell, 0.0f});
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
    auto result = cyphys::cook::cookTriangleMesh(mesh);
    CHECK(result.ok());
    return result.value;
}

/// B7: shots from 50 m to 2 km, passing close to a round shape on either side: they hit it or miss it as they should,
/// and at the right place. The same shapes alone, and as the small child of a compound 1 km wide.
void longShots() {
    struct Target {
        ShapePtr shape;
        float radius;
    };
    const Target targets[] = {
        {std::make_shared<cyphys::SphereShape>(12.0f), 12.0f},
        {std::make_shared<cyphys::CapsuleShape>(20.0f, 60.0f), 20.0f},
        {std::make_shared<cyphys::CylinderShape>(20.0f, 60.0f), 20.0f},
    };
    Random random(1);
    for (const Target& target : targets) {
        for (const bool inCompound : {false, true}) {
            PhysicsWorld world;
            if (inCompound) {
                // The origin of the compound is 500 m from the child.
                std::vector<cyphys::SubShape> children(2);
                children[0].shape = target.shape;
                children[0].localTransform = {{50000.0f, 0.0f, 0.0f}, Quat::identity()};
                children[1].shape = std::make_shared<cyphys::BoxShape>(Vec3{10, 10, 10});
                children[1].localTransform = {{-50000.0f, 0.0f, 0.0f}, Quat::identity()};
                (void)addStatic(world, std::make_shared<cyphys::CompoundShape>(children), {-50000.0, 0, 0});
            } else {
                (void)addStatic(world, target.shape, {0, 0, 0});
            }
            for (const double distance : {5000.0, 20000.0, 50000.0, 100000.0, 200000.0}) {
                int wrong = 0;
                double worst = 0.0;
                for (int i = 0; i < 4000; ++i) {
                    const double azimuth = random.between(0.2, 2.9); // away from the axis of the compound
                    const Vec3 dir = cyskalyr::normalize(Vec3{static_cast<float>(std::cos(azimuth)), static_cast<float>(std::sin(azimuth)), 0.0f});
                    const DVec3 d = cyskalyr::normalize(DVec3(dir));
                    const DVec3 side{-d.y, d.x, 0.0};
                    const double offset = random.between(-2.0, 2.0) * target.radius;
                    const DVec3 origin = d * -distance + side * offset;
                    const double inside = target.radius - std::fabs(offset);
                    if (std::fabs(inside) < 0.2) continue; // too close to call
                    cyphys::RaycastHit hit;
                    const bool touched = world.queries().raycast(origin, dir, static_cast<float>(2.0 * distance), cyphys::QueryFilter{}, hit);
                    if (touched != (inside > 0.0)) {
                        ++wrong;
                    } else if (touched) {
                        const double exact = distance - std::sqrt(target.radius * target.radius - offset * offset);
                        worst = (std::max)(worst, std::fabs(exact - static_cast<double>(hit.distance)));
                        CHECK(cyskalyr::dot(hit.normal, dir) < 0.0f);
                    }
                }
                CHECK(wrong == 0);
                CHECK(worst < 0.5);
            }
        }
    }
}

/// B7: a ray aimed at the edge between two triangles hits one of them, from near or far.
void raysOnSeams() {
    constexpr float kCell = 50.0f;
    const ShapePtr floors[] = {
        gridMesh(80, kCell),
        std::make_shared<cyphys::HeightFieldShape>(81, 81, kCell, kCell, std::vector<float>(81 * 81, 0.0f)),
    };
    Random random(2);
    for (const ShapePtr& floor : floors) {
        const double centre = floor->type() == cyphys::ShapeType::HeightField ? 40.0 * kCell : 0.0;
        for (const Quat& turn : {Quat::identity(), Quat::fromAxisAngle(cyskalyr::normalize(Vec3{1, 2, 3}), 0.7f)}) {
            PhysicsWorld world;
            const DVec3 place{13.7, -55.1, 3.3};
            (void)addStatic(world, floor, place, turn);
            for (const double distance : {100.0, 1000.0, 10000.0, 100000.0}) {
                int through = 0;
                for (int i = 0; i < 6000; ++i) {
                    Vec3 aim{static_cast<float>(std::floor(random.between(-38, 38)) * kCell + centre), static_cast<float>(random.between(-1900, 1900) + centre), 0.0f};
                    if (i % 3 == 0) { // a corner
                        aim.y = static_cast<float>(std::floor(random.between(-38, 38)) * kCell + centre);
                    }
                    const Vec3 down = cyskalyr::normalize(Vec3{static_cast<float>(random.between(-1, 1)), static_cast<float>(random.between(-1, 1)), static_cast<float>(random.between(-1, -0.15))});
                    const Vec3 dir = cyskalyr::rotate(turn, down);
                    const DVec3 origin = place + DVec3(cyskalyr::rotate(turn, aim)) - DVec3(dir) * distance;
                    cyphys::RaycastHit hit;
                    if (!world.queries().raycast(origin, dir, static_cast<float>(1.5 * distance), anyShape(), hit)) {
                        ++through;
                    }
                }
                CHECK(through == 0);
            }
        }
    }
}

} // namespace

int main() {
    longShots();
    raysOnSeams();
    if (gFailures != 0) {
        std::cerr << gFailures << " failure(s) in cyphys_query_regression\n";
        return 1;
    }
    std::cout << "[PASS] cyphys_query_regression\n";
    return 0;
}
