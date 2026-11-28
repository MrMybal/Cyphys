#pragma once

#include "cyphys/collision/Shape.h"

#include <cstdint>
#include <vector>

namespace cyphys {

struct ConvexFace {
    Vec3 normal = Vec3::unitY();
    float distance = 0.0f; // plane equation: dot(normal, p) - distance = 0
    uint32_t firstIndex = 0;
    uint32_t indexCount = 0;
};

class ConvexHullShape final : public Shape {
public:
    ConvexHullShape() noexcept { flags_ = ShapeFlag_SimpleCollision; }

    ConvexHullShape(
        std::vector<Vec3> vertices,
        std::vector<ConvexFace> faces,
        std::vector<uint32_t> faceIndices,
        float volume,
        Vec3 centerOfMass,
        InertiaTensor unitInertia) noexcept;

    [[nodiscard]] const std::vector<Vec3>& vertices() const noexcept { return vertices_; }
    [[nodiscard]] const std::vector<ConvexFace>& faces() const noexcept { return faces_; }
    [[nodiscard]] const std::vector<uint32_t>& faceIndices() const noexcept { return faceIndices_; }
    [[nodiscard]] float volume() const noexcept { return volume_; }
    [[nodiscard]] const Vec3& centerOfMass() const noexcept { return centerOfMass_; }
    [[nodiscard]] const InertiaTensor& unitInertia() const noexcept { return unitInertia_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::ConvexHull; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }
    [[nodiscard]] Aabb3f localBounds() const noexcept override { return bounds_; }

    [[nodiscard]] Vec3 support(const Vec3& dir) const noexcept override;
    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const Vec3& origin,
        const Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    std::vector<Vec3> vertices_;
    std::vector<ConvexFace> faces_;
    std::vector<uint32_t> faceIndices_;
    Aabb3f bounds_ = Aabb3f::empty();
    float volume_ = 1.0f;
    Vec3 centerOfMass_ = Vec3::zero();
    InertiaTensor unitInertia_ = InertiaTensor::fromDiagonal({1.0f, 1.0f, 1.0f});
};

} // namespace cyphys
