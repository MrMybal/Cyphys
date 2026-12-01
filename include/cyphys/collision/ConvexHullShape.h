#pragma once

#include "cyphys/collision/Shape.h"

#include <cstdint>
#include <vector>

namespace cyphys {

struct ConvexFace {
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    float distance = 0.0f; // plane equation: dot(normal, p) - distance = 0
    uint32_t firstIndex = 0;
    uint32_t indexCount = 0;
};

class ConvexHullShape final : public Shape {
public:
    ConvexHullShape() noexcept { flags_ = ShapeFlag_SimpleCollision; }

    ConvexHullShape(
        std::vector<cyskalyr::Vec3> vertices,
        std::vector<ConvexFace> faces,
        std::vector<uint32_t> faceIndices,
        float volume,
        cyskalyr::Vec3 centerOfMass,
        InertiaTensor unitInertia);

    /// Hulls with at least this many vertices answer support() by hill-climbing on the vertex adjacency
    /// graph (built from the face polygons) instead of a linear scan. Same result as the linear scan: the
    /// lowest-index vertex among those with the maximal dot product.
    static constexpr size_t kHillClimbMinVertices = 24;

    [[nodiscard]] const std::vector<cyskalyr::Vec3>& vertices() const noexcept { return vertices_; }
    [[nodiscard]] const std::vector<ConvexFace>& faces() const noexcept { return faces_; }
    [[nodiscard]] const std::vector<uint32_t>& faceIndices() const noexcept { return faceIndices_; }
    [[nodiscard]] float volume() const noexcept { return volume_; }
    [[nodiscard]] const cyskalyr::Vec3& centerOfMass() const noexcept { return centerOfMass_; }
    [[nodiscard]] const InertiaTensor& unitInertia() const noexcept { return unitInertia_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::ConvexHull; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }
    [[nodiscard]] cyskalyr::Aabb localBounds() const noexcept override { return bounds_; }

    [[nodiscard]] cyskalyr::Vec3 support(const cyskalyr::Vec3& dir) const noexcept override;
    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    std::vector<cyskalyr::Vec3> vertices_;
    std::vector<ConvexFace> faces_;
    std::vector<uint32_t> faceIndices_;
    /// CSR vertex adjacency (neighbours of vertex v: adjacency_[adjacencyOffsets_[v] .. adjacencyOffsets_[v+1])).
    std::vector<uint32_t> adjacencyOffsets_;
    std::vector<uint32_t> adjacency_;
    cyskalyr::Aabb bounds_ = cyskalyr::Aabb::empty();
    float volume_ = 1.0e6f; // cm^3
    cyskalyr::Vec3 centerOfMass_ = cyskalyr::Vec3::zero();
    InertiaTensor unitInertia_ = InertiaTensor::fromDiagonal({1.0f, 1.0f, 1.0f});
};

} // namespace cyphys
