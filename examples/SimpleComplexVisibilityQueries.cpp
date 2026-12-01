#include "cyphys/Cyphys.h"

#include <cmath>
#include <iostream>

int main() {
    cyphys::SceneQueries queries;

    auto simpleBox = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{200.0f, 200.0f, 200.0f});

    cyphys::cook::MeshInput foliage;
    foliage.vertices = {{-200, -200, 0}, {-200, 200, 0}, {200, -200, 0}, {200, 200, 0}};
    foliage.uvs = {{0, 0}, {1, 0}, {0, 1}, {1, 1}};
    foliage.indices = {0, 2, 1, 1, 2, 3};
    foliage.triangleMaterialSlots = {3, 3};
    foliage.triangleSurfaceFlags = {
        cyphys::TriangleSurfaceFlag_AlphaTested | cyphys::TriangleSurfaceFlag_BlocksVisibility,
        cyphys::TriangleSurfaceFlag_AlphaTested | cyphys::TriangleSurfaceFlag_BlocksVisibility,
    };
    auto complexVisMesh = cyphys::cook::cookTriangleMesh(foliage).value;

    cyphys::QueryBodyEntry prop;
    prop.bodyId = cyphys::BodyId{1, 1};
    prop.layer = cyphys::BroadPhaseLayer::Static;
    prop.simpleShape = simpleBox;
    prop.complexShape = complexVisMesh;
    prop.visibilityShape = complexVisMesh;
    queries.upsertBody(prop);

    cyphys::RaycastHit hSimple{}, hComplex{}, hVisCenter{}, hVisCorner{};
    const cyskalyr::Vec3 down{0.0f, 0.0f, -1.0f};

    cyphys::QueryFilter fSimple{};
    fSimple.complexity = cyphys::QueryComplexity::Simple;
    const bool okS = queries.raycast({0.0, 0.0, 500.0}, down, 1000.0f, fSimple, hSimple);

    cyphys::QueryFilter fComplex{};
    fComplex.complexity = cyphys::QueryComplexity::Complex;
    const bool okC = queries.raycast({0.0, 0.0, 500.0}, down, 1000.0f, fComplex, hComplex);

    cyphys::QueryFilter fVis{};
    fVis.complexity = cyphys::QueryComplexity::Visibility;
    fVis.alphaTest = [](cyphys::BodyId, uint32_t, uint16_t, float u, float v) {
        return std::fabs(u - 0.5f) > 0.25f || std::fabs(v - 0.5f) > 0.25f;
    };
    const bool okVC = queries.raycast({0.0, 0.0, 500.0}, down, 1000.0f, fVis, hVisCenter);
    const bool okVK = queries.raycast({150.0, 150.0, 500.0}, down, 1000.0f, fVis, hVisCorner);

    std::cout << "Simple / Complex / Visibility Queries:\n"
              << "  Simple hit=" << okS << " dist=" << hSimple.distance << " cm\n"
              << "  Complex hit=" << okC << " dist=" << hComplex.distance << " cm\n"
              << "  Visibility (center alpha hole) hit=" << okVC << "\n"
              << "  Visibility (opaque corner) hit=" << okVK << " dist=" << hVisCorner.distance
              << " cm mat=" << hVisCorner.materialSlotId << "\n";
    return (okS && okC && !okVC && okVK) ? 0 : 1;
}
