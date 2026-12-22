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
#include <chrono>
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
using Shape = cyphys::Shape;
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

/// Rolling ground of `cells` x `cells` squares, as one shape (a height field, or its triangles from `firstCell` on, for
/// `count` cells each way) with its corner at the origin.
float groundHeight(int x, int y) {
    return 60.0f * std::sin(static_cast<float>(x) * 0.31f) * std::cos(static_cast<float>(y) * 0.23f) + ((x * 7 + y * 13) % 5 == 0 ? 25.0f : 0.0f);
}

ShapePtr groundField(int cells, float cell) {
    std::vector<float> heights;
    for (int y = 0; y <= cells; ++y) {
        for (int x = 0; x <= cells; ++x) {
            heights.push_back(groundHeight(x, y));
        }
    }
    const uint32_t samples = static_cast<uint32_t>(cells) + 1;
    return std::make_shared<cyphys::HeightFieldShape>(samples, samples, cell, cell, heights);
}

ShapePtr groundMesh(int firstX, int firstY, int count, float cell) {
    cyphys::cook::MeshInput mesh;
    for (int y = firstY; y <= firstY + count; ++y) {
        for (int x = firstX; x <= firstX + count; ++x) {
            mesh.vertices.push_back({static_cast<float>(x) * cell, static_cast<float>(y) * cell, groundHeight(x, y)});
        }
    }
    const uint32_t row = static_cast<uint32_t>(count) + 1;
    for (uint32_t y = 0; y + 1 < row; ++y) {
        for (uint32_t x = 0; x + 1 < row; ++x) {
            const uint32_t a = y * row + x;
            for (const uint32_t i : {a, a + 1, a + row, a + row, a + 1, a + row + 1}) { // the diagonal of a height field
                mesh.indices.push_back(i);
            }
        }
    }
    auto result = cyphys::cook::cookTriangleMesh(mesh);
    CHECK(result.ok());
    return result.value;
}

/// O1: a sweep finds the same thing on a large mesh, on the same ground as a height field and on the same ground cut in
/// small meshes, wherever it goes: only what lies along the way is looked at, but nothing on the way is forgotten.
void sweepsMissNothing() {
    constexpr int kCells = 48;
    constexpr int kTile = 6;
    constexpr float kCell = 50.0f;
    const Quat turn = Quat::fromAxisAngle(cyskalyr::normalize(Vec3{1, -2, 5}), 0.6f);
    const DVec3 place{-1200.0, 350.0, 80.0};
    PhysicsWorld whole;
    PhysicsWorld field;
    PhysicsWorld tiles;
    (void)addStatic(whole, groundMesh(0, 0, kCells, kCell), place, turn);
    (void)addStatic(field, groundField(kCells, kCell), place, turn);
    for (int y = 0; y < kCells; y += kTile) {
        for (int x = 0; x < kCells; x += kTile) {
            (void)addStatic(tiles, groundMesh(x, y, kTile, kCell), place, turn);
        }
    }
    const ShapePtr shapes[] = {
        std::make_shared<cyphys::SphereShape>(10.0f),
        std::make_shared<cyphys::CapsuleShape>(8.0f, 40.0f),
        std::make_shared<cyphys::BoxShape>(Vec3{60.0f, 15.0f, 5.0f}),
    };
    Random random(3);
    int hits = 0;
    int different = 0;
    int differentField = 0;
    for (int i = 0; i < 6000; ++i) {
        const Shape& shape = *shapes[i % 3];
        const auto inGround = [&](double low, double high) {
            return DVec3(cyskalyr::rotate(turn, Vec3{static_cast<float>(random.between(-300, 2700)), static_cast<float>(random.between(-300, 2700)),
                                                     static_cast<float>(random.between(low, high))})) + place;
        };
        cyskalyr::WorldRigidTransform from;
        from.translation = inGround(-100, 250);
        from.rotation = Quat::fromAxisAngle(cyskalyr::normalize(Vec3{1, static_cast<float>(random.between(-1, 1)), 0.3f}), static_cast<float>(random.between(-3, 3)));
        Vec3 way(inGround(-100, 250) - from.translation);
        if (i % 7 == 0) way = cyskalyr::rotate(turn, Vec3{i % 2 == 0 ? 1.0f : -1.0f, 0.0f, 0.0f}); // along the grid
        if (i % 7 == 1) way = cyskalyr::rotate(turn, Vec3{0.0f, 0.0f, i % 2 == 0 ? 1.0f : -1.0f}); // straight through
        const float length = static_cast<float>(random.between(1, i % 5 == 0 ? 40 : 4000));
        cyphys::ShapeCastHit a, b, c;
        const bool hitWhole = whole.queries().shapeCast(shape, from, way, length, anyShape(), a);
        const bool hitTiles = tiles.queries().shapeCast(shape, from, way, length, anyShape(), b);
        const bool hitField = field.queries().shapeCast(shape, from, way, length, anyShape(), c);
        hits += hitWhole ? 1 : 0;
        different += (hitWhole != hitTiles || (hitWhole && a.fraction != b.fraction)) ? 1 : 0;
        // The height field stores its x and y otherwise: the same place, not always to the last bit.
        differentField += (hitWhole != hitField || (hitWhole && std::fabs(a.fraction - c.fraction) * length > 0.02f)) ? 1 : 0;
    }
    CHECK(hits > 2000 && hits < 5800);
    CHECK(different == 0);
    CHECK(differentField == 0);
}

/// A3: the cells of a height field have materials, and some are holes. It is then the same ground as a mesh without the
/// triangles of the holes, for rays, sweeps and overlaps.
void terrainWithHoles() {
    using cyphys::HeightFieldShape;
    constexpr int kCells = 40;
    constexpr float kCell = 50.0f;
    Random random(11);
    std::vector<float> heights;
    std::vector<uint16_t> materials;
    cyphys::cook::MeshInput mesh;
    for (int y = 0; y <= kCells; ++y) {
        for (int x = 0; x <= kCells; ++x) {
            heights.push_back(groundHeight(x, y));
            mesh.vertices.push_back({static_cast<float>(x) * kCell, static_cast<float>(y) * kCell, heights.back()});
        }
    }
    for (int y = 0; y < kCells; ++y) {
        for (int x = 0; x < kCells; ++x) {
            // A wide pit, holes of one cell here and there, and the first and the last cells of the grid.
            const bool pit = x >= 12 && x < 18 && y >= 20 && y < 29;
            const bool corner = (x == 0 && y == 0) || (x == kCells - 1 && y == kCells - 1);
            const bool hole = pit || corner || random.between(0, 1) < 0.15;
            materials.push_back(hole ? HeightFieldShape::kHole : static_cast<uint16_t>(1 + (x * 5 + y * 3) % 9));
            if (hole) continue;
            const uint32_t row = kCells + 1;
            const uint32_t a = static_cast<uint32_t>(y) * row + static_cast<uint32_t>(x);
            for (const uint32_t i : {a, a + 1, a + row, a + row, a + 1, a + row + 1}) {
                mesh.indices.push_back(i);
            }
            mesh.triangleMaterialSlots.insert(mesh.triangleMaterialSlots.end(), 2, materials.back());
        }
    }
    // What some tools write where there is no ground, in the middle of the pit: it must not show in the bounds.
    heights[24 * (kCells + 1) + 15] = -1.0e30f;

    const auto field = std::make_shared<HeightFieldShape>(kCells + 1u, kCells + 1u, kCell, kCell, heights, materials);
    const auto same = cyphys::cook::cookTriangleMesh(mesh);
    CHECK(same.ok() && field->hasHoles());
    CHECK(field->localBounds().lower.z > -100.0f);
    CHECK(field->materialAt(15.0f * kCell, 24.0f * kCell) == HeightFieldShape::kHole);
    CHECK(field->materialAt(-1.0f, 100.0f) == HeightFieldShape::kHole);
    for (int i = 0; i < 200; ++i) {
        const int x = static_cast<int>(random.between(0, kCells));
        const int y = static_cast<int>(random.between(0, kCells));
        CHECK(field->materialAt((static_cast<float>(x) + 0.5f) * kCell, (static_cast<float>(y) + 0.1f) * kCell) == materials[static_cast<size_t>(y * kCells + x)]);
    }

    const Quat turn = Quat::fromAxisAngle(cyskalyr::normalize(Vec3{1, -2, 5}), 0.6f);
    const DVec3 place{-1200.0, 350.0, 80.0};
    PhysicsWorld fields;
    PhysicsWorld meshes;
    (void)addStatic(fields, field, place, turn);
    (void)addStatic(meshes, same.value, place, turn);
    const ShapePtr shapes[] = {
        std::make_shared<cyphys::SphereShape>(10.0f),
        std::make_shared<cyphys::CapsuleShape>(8.0f, 40.0f),
        std::make_shared<cyphys::BoxShape>(Vec3{30.0f, 15.0f, 5.0f}),
    };
    int hits[3] = {};
    int different[3] = {};
    std::vector<cyphys::OverlapHit> overlapA;
    std::vector<cyphys::OverlapHit> overlapB;
    for (int i = 0; i < 12000; ++i) {
        const auto inGround = [&](double low, double high) {
            return DVec3(cyskalyr::rotate(turn, Vec3{static_cast<float>(random.between(-100, 2100)), static_cast<float>(random.between(-100, 2100)),
                                                     static_cast<float>(random.between(low, high))})) + place;
        };
        cyskalyr::WorldRigidTransform from;
        from.translation = inGround(-60, 200);
        from.rotation = Quat::fromAxisAngle(cyskalyr::normalize(Vec3{1, static_cast<float>(random.between(-1, 1)), 0.3f}), static_cast<float>(random.between(-3, 3)));
        Vec3 way = cyskalyr::rotate(turn, Vec3{0.0f, 0.0f, -1.0f}); // straight down
        if (i % 3 != 0) way = cyskalyr::normalize(Vec3(inGround(-60, 200) - from.translation));
        const float length = static_cast<float>(random.between(1, 2500));

        cyphys::RaycastHit rayA, rayB;
        const bool hitA = fields.queries().raycast(from.translation, way, length, anyShape(), rayA);
        const bool hitB = meshes.queries().raycast(from.translation, way, length, anyShape(), rayB);
        hits[0] += hitA ? 1 : 0;
        different[0] += (hitA != hitB || (hitA && (std::fabs(rayA.distance - rayB.distance) > 0.02f || rayA.materialSlotId != rayB.materialSlotId))) ? 1 : 0;
        if (hitA) CHECK(rayA.materialSlotId == field->triangleMaterial(rayA.subIndex));

        const Shape& shape = *shapes[i % 3];
        cyphys::ShapeCastHit castA, castB;
        const bool metA = fields.queries().shapeCast(shape, from, way, length, anyShape(), castA);
        const bool metB = meshes.queries().shapeCast(shape, from, way, length, anyShape(), castB);
        hits[1] += metA ? 1 : 0;
        different[1] += (metA != metB || (metA && std::fabs(castA.fraction - castB.fraction) * length > 0.02f)) ? 1 : 0;
        if (metA) CHECK(castA.materialSlotId == field->triangleMaterial(castA.subIndex) && castA.materialSlotId != HeightFieldShape::kHole);
        if (metB) CHECK(castB.materialSlotId != 0);

        fields.queries().overlap(shape, from, anyShape(), overlapA);
        meshes.queries().overlap(shape, from, anyShape(), overlapB);
        hits[2] += overlapA.empty() ? 0 : 1;
        different[2] += overlapA.size() != overlapB.size() ? 1 : 0;
    }
    // Two triangles of different materials may be hit along the edge they share.
    CHECK(hits[0] > 4000 && different[0] <= 3);
    CHECK(hits[1] > 4000 && different[1] == 0);
    CHECK(hits[2] > 1000 && different[2] == 0);

    // The walk of a ray along the cells against every triangle in turn.
    for (int i = 0; i < 3000; ++i) {
        const auto point = [&] {
            return Vec3{static_cast<float>(random.between(-100, 2100)), static_cast<float>(random.between(-100, 2100)), static_cast<float>(random.between(-60, 200))};
        };
        const Vec3 from = point();
        const Vec3 way = cyskalyr::normalize(point() - from);
        cyphys::LocalRayHit a, b;
        const bool hitA = field->raycastLocal(from, way, 4000.0f, a);
        const bool hitB = field->raycastBruteForceLocal(from, way, 4000.0f, b);
        CHECK(hitA == hitB && (!hitA || (a.t == b.t && a.subIndex == b.subIndex && a.materialSlotId == b.materialSlotId)));
    }

    // On flat ground no edge is active but around the holes and the terrain.
    std::vector<uint16_t> one(9, 0);
    one[4] = HeightFieldShape::kHole;
    const HeightFieldShape flat(4u, 4u, kCell, kCell, std::vector<float>(16, 0.0f), one);
    CHECK((flat.cellTriangle(1, 0, 1).activeEdges & 4u) != 0); // the edge of the hole
    CHECK((flat.cellTriangle(0, 1, 1).activeEdges & 2u) != 0);
    CHECK((flat.cellTriangle(2, 1, 0).activeEdges & 4u) != 0);
    CHECK((flat.cellTriangle(1, 2, 0).activeEdges & 1u) != 0);
    CHECK(flat.cellTriangle(1, 0, 0).activeEdges == 1u); // the edge of the terrain
    CHECK(flat.cellTriangle(2, 2, 0).activeEdges == 0u);
    int triangles = 0;
    flat.queryTrianglesLocal(flat.localBounds(), [&](const cyphys::HeightFieldTriangle&) { ++triangles; });
    CHECK(triangles == 16);

    // Nothing but holes, and a list of the wrong size: nothing to touch.
    const HeightFieldShape nothing(3u, 3u, kCell, kCell, std::vector<float>(9, 5.0f), std::vector<uint16_t>(4, HeightFieldShape::kHole));
    const HeightFieldShape wrong(3u, 3u, kCell, kCell, std::vector<float>(9, 5.0f), std::vector<uint16_t>(9, 1));
    cyphys::LocalRayHit hit;
    CHECK(!nothing.raycastLocal({20, 30, 100}, {0, 0, -1}, 200.0f, hit));
    CHECK(!wrong.raycastLocal({20, 30, 100}, {0, 0, -1}, 200.0f, hit) && wrong.gridWidth() == 0);
}

/// O1: a long sweep costs what lies along it. Across the diagonal of a level it looked at all of its triangles, fifty
/// times the work of the same sweep along an axis.
void longSweepsStayCheap() {
    constexpr int kCells = 256;
    constexpr float kCell = 50.0f;
    const cyphys::SphereShape ball(10.0f);
    for (const ShapePtr& ground : {groundMesh(0, 0, kCells, kCell), groundField(kCells, kCell)}) {
        PhysicsWorld world;
        (void)addStatic(world, ground, {0, 0, 0});
        (void)addStatic(world, std::make_shared<cyphys::BoxShape>(Vec3{10, 10, 500}), {-500, -500, 0});
        const auto cost = [&](const Vec3& way) { // of 128 m just over the ground and a little downwards, in seconds
            const Vec3 dir = cyskalyr::normalize(way);
            double best = 1e30;
            for (int repeat = 0; repeat < 9; ++repeat) {
                const auto start = std::chrono::steady_clock::now();
                for (int i = 0; i < 20; ++i) {
                    cyskalyr::WorldRigidTransform from;
                    from.translation = {200.0 + i * 31.0, 300.0 + i * 17.0, 400.0};
                    cyphys::ShapeCastHit hit;
                    CHECK(world.queries().shapeCast(ball, from, dir, 12800.0f, anyShape(), hit));
                }
                best = (std::min)(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
            }
            return best;
        };
        CHECK(cost({1.0f, 1.0f, -0.05f}) < 10.0 * cost({1.0f, 0.0f, -0.05f}));
    }
    // The same among many bodies.
    PhysicsWorld world;
    const ShapePtr crate = std::make_shared<cyphys::BoxShape>(Vec3{40, 40, 40});
    for (int y = 0; y < 100; ++y) {
        for (int x = 0; x < 100; ++x) {
            (void)addStatic(world, crate, {x * 100.0, y * 100.0, 0.0});
        }
    }
    static int asked = 0; // bodies looked at
    cyphys::QueryFilter counting;
    counting.ignoreFn = [](const void*, BodyId) { ++asked; return false; };
    cyskalyr::WorldRigidTransform from;
    from.translation = {-20.0, -20.0, 75.0}; // 5 cm over the crates
    cyphys::ShapeCastHit hit;
    CHECK(!world.queries().shapeCast(cyphys::SphereShape(30.0f), from, {1, 1, 0}, 14000.0f, counting, hit));
    CHECK(asked > 50 && asked < 1000); // of 10,000
}

/// O2: a compound of thousands of children answers like the same children in compounds of a few, and in a time that does
/// not follow their number.
void compoundsOfManyChildren() {
    Random random(4);
    const auto place = [&](float reach) {
        return cyskalyr::RigidTransform{
            Vec3{static_cast<float>(random.between(-reach, reach)), static_cast<float>(random.between(-reach, reach)), static_cast<float>(random.between(-300, 300))},
            Quat::fromAxisAngle(cyskalyr::normalize(Vec3{1, static_cast<float>(random.between(-1, 1)), 0.4f}), static_cast<float>(random.between(-3, 3)))};
    };
    constexpr int kChildren = 1600;
    constexpr int kGroup = 16;
    const ShapePtr ground = groundMesh(0, 0, 4, 40.0f);
    std::vector<cyphys::SubShape> children(kChildren);
    for (int i = 0; i < kChildren; ++i) {
        cyphys::SubShape& child = children[static_cast<size_t>(i)];
        child.localTransform = place(1500.0f);
        const float size = static_cast<float>(random.between(5, 60));
        switch (i % 5) {
        case 0: child.shape = std::make_shared<cyphys::SphereShape>(size); break;
        case 1: child.shape = std::make_shared<cyphys::BoxShape>(Vec3{size, 10.0f, 25.0f}); break;
        case 2: child.shape = std::make_shared<cyphys::CapsuleShape>(10.0f, size); break;
        case 3: child.shape = (i % 10 == 3) ? ground : nullptr; break;
        default: { // a compound itself, of many
            std::vector<cyphys::SubShape> inner(i % 100 == 4 ? 40 : 3);
            for (cyphys::SubShape& s : inner) {
                s.shape = std::make_shared<cyphys::SphereShape>(8.0f);
                s.localTransform.translation = place(80.0f).translation * 0.3f;
            }
            child.shape = std::make_shared<cyphys::CompoundShape>(inner);
        }
        }
        if (i % 50 == 7) child = children[static_cast<size_t>(i - 1)]; // twice the same one, at the same place
    }
    PhysicsWorld one;
    PhysicsWorld groups;
    const Quat turn = Quat::fromAxisAngle(cyskalyr::normalize(Vec3{2, 1, 1}), 1.1f);
    (void)addStatic(one, std::make_shared<cyphys::CompoundShape>(children), {100, 200, 300}, turn);
    std::vector<BodyId> bodies;
    for (int i = 0; i < kChildren; i += kGroup) {
        bodies.push_back(addStatic(groups, std::make_shared<cyphys::CompoundShape>(std::vector<cyphys::SubShape>(children.begin() + i, children.begin() + i + kGroup)), {100, 200, 300}, turn));
    }
    const auto childOf = [&](BodyId body, uint32_t child) {
        return static_cast<uint32_t>(std::find(bodies.begin(), bodies.end(), body) - bodies.begin()) * kGroup + child;
    };
    const cyphys::BoxShape probe(Vec3{90.0f, 40.0f, 30.0f});
    int rays = 0;
    int sweeps = 0;
    int overlaps = 0;
    int different = 0;
    for (int i = 0; i < 5000; ++i) {
        cyskalyr::WorldRigidTransform from;
        from.translation = DVec3(place(2000.0f).translation) + DVec3{100, 200, 300};
        from.rotation = place(1.0f).rotation;
        const Vec3 way(DVec3(place(1500.0f).translation) + DVec3{100, 200, 300} - from.translation);
        cyphys::RaycastHit r1, r2;
        const bool ray1 = one.queries().raycast(from.translation, way, 5000.0f, anyShape(), r1);
        const bool ray2 = groups.queries().raycast(from.translation, way, 5000.0f, anyShape(), r2);
        rays += ray1 ? 1 : 0;
        // Of two children at the same place, either one is right.
        const auto sameChild = [&](uint32_t a, uint32_t b) { return a == b || (a / 50 == b / 50 && a % 50 + b % 50 == 13); };
        if (ray1 != ray2 || (ray1 && (r1.distance != r2.distance || !sameChild(r1.childIndex, childOf(r2.bodyId, r2.childIndex))))) ++different;
        cyphys::ShapeCastHit s1, s2;
        const bool sweep1 = one.queries().shapeCast(probe, from, way, 5000.0f, anyShape(), s1);
        const bool sweep2 = groups.queries().shapeCast(probe, from, way, 5000.0f, anyShape(), s2);
        sweeps += sweep1 ? 1 : 0;
        if (sweep1 != sweep2 || (sweep1 && s1.fraction != s2.fraction)) ++different;
        std::vector<cyphys::OverlapHit> o1, o2;
        one.queries().overlap(probe, from, anyShape(), o1);
        groups.queries().overlap(probe, from, anyShape(), o2);
        overlaps += o1.empty() ? 0 : 1;
        uint32_t lowest = 0xFFFFFFFFu;
        for (const cyphys::OverlapHit& o : o2) lowest = (std::min)(lowest, childOf(o.bodyId, o.childIndex));
        if (o1.empty() != o2.empty() || (!o1.empty() && o1[0].childIndex != lowest)) ++different;
    }
    CHECK(rays > 1000 && rays < 4900);
    CHECK(sweeps > 1000 && sweeps < 4990);
    CHECK(overlaps > 200 && overlaps < 4000);
    CHECK(different == 0);

    // The cost of a ray and of a sweep, 4,096 children against 16.
    const auto cost = [](int count, bool sweep) {
        std::vector<cyphys::SubShape> row(static_cast<size_t>(count));
        for (int i = 0; i < count; ++i) {
            row[static_cast<size_t>(i)].shape = std::make_shared<cyphys::BoxShape>(Vec3{10, 10, 10});
            row[static_cast<size_t>(i)].localTransform.translation = {static_cast<float>(i % 64) * 30.0f, static_cast<float>(i / 64) * 30.0f, 0.0f};
        }
        PhysicsWorld world;
        (void)addStatic(world, std::make_shared<cyphys::CompoundShape>(row), {0, 0, 0});
        const cyphys::SphereShape ball(5.0f);
        double best = 1e30;
        for (int repeat = 0; repeat < 9; ++repeat) {
            const auto start = std::chrono::steady_clock::now();
            for (int i = 0; i < 50; ++i) {
                cyskalyr::WorldRigidTransform from;
                from.translation = {-100.0, i % 9 - 4.0, 2.0};
                cyphys::RaycastHit ray;
                cyphys::ShapeCastHit cast;
                CHECK(sweep ? world.queries().shapeCast(ball, from, {1, 0, 0}, 1000.0f, anyShape(), cast)
                            : world.queries().raycast(from.translation, {1, 0, 0}, 1000.0f, anyShape(), ray));
            }
            best = (std::min)(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
        }
        return best;
    };
    CHECK(cost(4096, false) < 40.0 * cost(16, false));
    CHECK(cost(4096, true) < 40.0 * cost(16, true));
}

/// O2: things stand on a floor made of one compound of 1,600 tiles, a grid of 36 balls in one piece included.
void standOnManyChildren() {
    std::vector<cyphys::SubShape> tiles(1600);
    for (size_t i = 0; i < tiles.size(); ++i) {
        tiles[i].shape = std::make_shared<cyphys::BoxShape>(Vec3{25, 25, 10});
        tiles[i].localTransform.translation = {static_cast<float>(i % 40) * 50.0f - 975.0f, static_cast<float>(i / 40) * 50.0f - 975.0f, -10.0f};
    }
    std::vector<cyphys::SubShape> balls(36);
    for (size_t i = 0; i < balls.size(); ++i) {
        balls[i].shape = std::make_shared<cyphys::SphereShape>(10.0f);
        balls[i].localTransform.translation = {static_cast<float>(i % 6) * 40.0f - 100.0f, static_cast<float>(i / 6) * 40.0f - 100.0f, 0.0f};
    }
    PhysicsWorld world;
    (void)addStatic(world, std::make_shared<cyphys::CompoundShape>(tiles), {0, 0, 0});
    std::vector<BodyId> bodies;
    for (int i = 0; i < 60; ++i) {
        BodyDesc d;
        d.motionType = cyphys::MotionType::Dynamic;
        d.shape = (i % 6 == 0) ? ShapePtr(std::make_shared<cyphys::CompoundShape>(balls)) : ShapePtr(std::make_shared<cyphys::BoxShape>(Vec3{15, 15, 10}));
        d.transform.translation = {(i % 10) * 180.0 - 800.0 + (i % 6 == 0 ? 0.0 : 7.0), (i / 10) * 300.0 - 750.0, 12.0};
        d.massOverride = 10.0f;
        bodies.push_back(world.createBody(d));
    }
    for (int i = 0; i < 120; ++i) world.step(1.0f / 60.0f);
    for (const BodyId id : bodies) {
        CHECK(std::fabs(world.getBodyTransform(id).translation.z - 10.0) < 0.5);
    }
}

/// The six faces of a box, as a mesh: hollow.
ShapePtr boxMesh(const Vec3& h) {
    cyphys::cook::MeshInput mesh;
    for (int i = 0; i < 8; ++i) {
        mesh.vertices.push_back({(i & 1) != 0 ? h.x : -h.x, (i & 2) != 0 ? h.y : -h.y, (i & 4) != 0 ? h.z : -h.z});
    }
    mesh.indices = {0, 2, 3, 0, 3, 1, 4, 5, 7, 4, 7, 6, 0, 1, 5, 0, 5, 4, 2, 6, 7, 2, 7, 3, 0, 4, 6, 0, 6, 2, 1, 3, 7, 1, 7, 5};
    auto result = cyphys::cook::cookTriangleMesh(mesh);
    CHECK(result.ok());
    return result.value;
}

/// B20: a mesh or a height field placed as an overlap query touches what its triangles touch, not what its bounds do.
void overlapsOfMeshes() {
    const auto touches = [](const PhysicsWorld& world, const Shape& shape, const cyskalyr::WorldRigidTransform& tf) {
        std::vector<cyphys::OverlapHit> hits;
        world.queries().overlap(shape, tf, anyShape(), hits);
        return !hits.empty();
    };
    const Vec3 big{60, 40, 50};
    const Vec3 small{15, 25, 20};
    const ShapePtr solid = std::make_shared<cyphys::BoxShape>(small);
    const ShapePtr hollow = boxMesh(small);
    const ShapePtr query = boxMesh(big);
    const cyphys::BoxShape solidQuery(big);
    std::vector<cyphys::SubShape> children(2);
    children[0].shape = std::make_shared<cyphys::SphereShape>(1.0f);
    children[0].localTransform.translation = {0, 0, 5000};
    children[1].shape = hollow;
    const ShapePtr group = std::make_shared<cyphys::CompoundShape>(children);

    // The targets are at the origin, one world each. The surfaces of two boxes touch when the boxes do, unless one is
    // inside the other: what two solid boxes say, already exact, tells what to expect.
    PhysicsWorld worlds[3];
    (void)addStatic(worlds[0], solid, DVec3::zero());
    (void)addStatic(worlds[1], hollow, DVec3::zero());
    (void)addStatic(worlds[2], group, DVec3::zero());
    Random random(20);
    int inside = 0;
    int apart = 0;
    int touching = 0;
    int wrong[3] = {};
    for (int i = 0; i < 4000; ++i) {
        const Quat q = cyskalyr::normalize(Quat{static_cast<float>(random.between(-1, 1)), static_cast<float>(random.between(-1, 1)),
                                                static_cast<float>(random.between(-1, 1)), static_cast<float>(random.between(0.1, 1))});
        const double reach = i % 2 == 0 ? 25.0 : 90.0;
        const cyskalyr::WorldRigidTransform tf{{random.between(-reach, reach), random.between(-reach, reach), random.between(-reach, reach)}, q};
        double margin = 1e9; // of the small box inside the big one
        for (int c = 0; c < 8; ++c) {
            const Vec3 corner{(c & 1) != 0 ? small.x : -small.x, (c & 2) != 0 ? small.y : -small.y, (c & 4) != 0 ? small.z : -small.z};
            const Vec3 p = cyskalyr::inverseRotate(q, Vec3(DVec3(corner) - tf.translation));
            margin = (std::min)(margin, static_cast<double>((std::min)({big.x - std::abs(p.x), big.y - std::abs(p.y), big.z - std::abs(p.z)})));
        }
        if (std::abs(margin) < 0.01) continue; // too close to call
        const bool contained = margin > 0.0;
        const bool expected = touches(worlds[0], solidQuery, tf) && !contained;
        inside += contained ? 1 : 0;
        touching += expected ? 1 : 0;
        apart += !contained && !expected ? 1 : 0;
        for (int w = 0; w < 3; ++w) {
            wrong[w] += touches(worlds[w], *query, tf) != expected ? 1 : 0;
        }
    }
    CHECK(inside > 200 && apart > 200 && touching > 200);
    CHECK(wrong[0] == 0);
    CHECK(wrong[1] == 0);
    CHECK(wrong[2] == 0);

    // What is touched is told: the child, and a triangle of it that is there.
    std::vector<cyphys::OverlapHit> hits;
    worlds[2].queries().overlap(*query, {{big.x, 0, 0}, Quat::identity()}, anyShape(), hits);
    CHECK(hits.size() == 1 && hits[0].childIndex == 1 && hits[0].subIndex < 12);

    // A terrain as the query, over a ball, a hollow box and a terrain: the same answer the other way round.
    const ShapePtr field = groundField(12, 50.0f);
    const ShapePtr land = groundMesh(0, 0, 12, 50.0f);
    const ShapePtr ball = std::make_shared<cyphys::SphereShape>(20.0f);
    PhysicsWorld ground;
    (void)addStatic(ground, field, DVec3::zero());
    int same = 0;
    int found = 0;
    for (const ShapePtr& target : {ball, solid, hollow, land, field}) {
        PhysicsWorld world;
        (void)addStatic(world, target, DVec3::zero());
        const bool large = target == land || target == field;
        for (int i = 0; i < 300; ++i) {
            const DVec3 at = large ? DVec3{random.between(-500, 500), random.between(-500, 500), random.between(-160, 160)}
                                   : DVec3{random.between(50, 550), random.between(50, 550), random.between(-100, 130)};
            const bool other = touches(ground, *target, {at, Quat::identity()});
            const bool terrain = touches(world, *field, {-at, Quat::identity()});
            const bool mesh = touches(world, *land, {-at, Quat::identity()});
            same += other == terrain && terrain == mesh ? 1 : 0;
            found += terrain ? 1 : 0;
        }
    }
    CHECK(same == 1500);
    CHECK(found > 300 && found < 1200);
}

/// A body that falls asleep is seen where it stopped, not where it was one step before.
void seenWhereItFellAsleep() {
    PhysicsWorld world{cyphys::PhysicsWorldConfig{.workerThreads = 1}};
    const auto ball = std::make_shared<cyphys::SphereShape>(20.0f);
    BodyDesc d;
    d.shape = ball;
    d.gravityFactor = 0.0f;
    d.linearDamping = 0.0f;
    d.linearVelocity = {0, 0, 3.0f}; // cm/s: slow enough to fall asleep
    const BodyId id = world.createBody(d);
    for (int i = 0; i < 600 && !world.isBodySleeping(id); ++i) world.step(1.0f / 60.0f);
    CHECK(world.isBodySleeping(id));
    cyphys::RaycastHit hit;
    CHECK(world.queries().raycast({0, 0, 100}, {0, 0, -1}, 200.0f, anyShape(), hit));
    CHECK(std::abs(100.0 - hit.distance - (world.getBodyTransform(id).translation.z + 20.0)) < 1e-3);
}

} // namespace

int main() {
    seenWhereItFellAsleep();
    overlapsOfMeshes();
    compoundsOfManyChildren();
    standOnManyChildren();
    sweepsMissNothing();
    terrainWithHoles();
    longSweepsStayCheap();
    longShots();
    raysOnSeams();
    if (gFailures != 0) {
        std::cerr << gFailures << " failure(s) in cyphys_query_regression\n";
        return 1;
    }
    std::cout << "[PASS] cyphys_query_regression\n";
    return 0;
}
