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

    /// Edge of the hull: its two vertices and the two faces it separates (f0 runs v0 -> v1, f1 runs v1 -> v0).
    struct Edge {
        uint16_t v0 = 0;
        uint16_t v1 = 0;
        uint16_t f0 = 0;
        uint16_t f1 = 0;
    };

    /// The hull laid out for the separating-axis test of the narrow phase. Vertices and planes are structures
    /// of arrays padded to a multiple of four with copies of their first entry. A plane has the normal of a
    /// face and touches the hull: its offset is the largest dot(normal, vertex), which is the face's own
    /// distance for a flat face and a little more for a face merged from nearly coplanar triangles.
    struct SatData {
        uint32_t vertexCount = 0;
        uint32_t faceCount = 0;
        std::vector<float> vertexX, vertexY, vertexZ;
        std::vector<float> planeX, planeY, planeZ, planeD;
        std::vector<Edge> edges;
        /// A point inside the hull and the radius of the largest ball around it that stays inside.
        cyskalyr::Vec3 center = cyskalyr::Vec3::zero();
        float innerRadius = 0.0f;
    };

    /// Largest hull the separating-axis test takes; a larger one collides through GJK and EPA.
    static constexpr size_t kSatMaxVertices = 128;
    static constexpr size_t kSatMaxFaces = 128;
    /// A closed convex surface has at most 3 V - 6 edges.
    static constexpr size_t kSatMaxEdges = 3 * kSatMaxVertices;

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
    /// Non-null when the faces are a closed surface around the vertices, each face polygon lying in the plane
    /// of its normal (what the cooker produces), and the hull is within kSatMaxVertices and kSatMaxFaces.
    /// Null otherwise: the hull then collides through GJK and EPA, which only read the vertices.
    [[nodiscard]] const SatData* satData() const noexcept { return satData_.vertexCount != 0u ? &satData_ : nullptr; }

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
    void buildSatData();

    std::vector<cyskalyr::Vec3> vertices_;
    std::vector<ConvexFace> faces_;
    std::vector<uint32_t> faceIndices_;
    SatData satData_;
    /// CSR vertex adjacency (neighbours of vertex v: adjacency_[adjacencyOffsets_[v] .. adjacencyOffsets_[v+1])).
    std::vector<uint32_t> adjacencyOffsets_;
    std::vector<uint32_t> adjacency_;
    cyskalyr::Aabb bounds_ = cyskalyr::Aabb::empty();
    float volume_ = 1.0e6f; // cm^3
    cyskalyr::Vec3 centerOfMass_ = cyskalyr::Vec3::zero();
    InertiaTensor unitInertia_ = InertiaTensor::fromDiagonal({1.0f, 1.0f, 1.0f});
};

} // namespace cyphys
