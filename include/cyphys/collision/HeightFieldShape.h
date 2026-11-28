#pragma once

#include "cyphys/collision/Shape.h"

#include <cstdint>
#include <functional>
#include <vector>

namespace cyphys {

class HeightFieldShape final : public Shape {
public:
    HeightFieldShape() noexcept {
        flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
    }

    HeightFieldShape(
        uint32_t width,
        uint32_t height,
        float cellSizeX,
        float cellSizeZ,
        std::vector<float> samples);

    [[nodiscard]] uint32_t gridWidth() const noexcept { return width_; }
    [[nodiscard]] uint32_t gridHeight() const noexcept { return height_; }
    [[nodiscard]] float cellSizeX() const noexcept { return cellSizeX_; }
    [[nodiscard]] float cellSizeZ() const noexcept { return cellSizeZ_; }
    [[nodiscard]] const std::vector<float>& samples() const noexcept { return samples_; }

    [[nodiscard]] float sampleAt(uint32_t ix, uint32_t iz) const noexcept;
    [[nodiscard]] float interpolateHeight(float x, float z) const noexcept;

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::HeightField; }
    [[nodiscard]] bool isConvex() const noexcept override { return false; }
    [[nodiscard]] Aabb3f localBounds() const noexcept override { return bounds_; }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const Vec3& origin,
        const Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

    /// Enumerates triangles overlapping queryBox: callback(v0, v1, v2, triId).
    void queryAabbLocal(
        const Aabb3f& queryBox,
        const std::function<void(const Vec3&, const Vec3&, const Vec3&, uint32_t)>& callback) const;

private:
    uint32_t width_ = 0;
    uint32_t height_ = 0;
    float cellSizeX_ = 1.0f;
    float cellSizeZ_ = 1.0f;
    std::vector<float> samples_;
    Aabb3f bounds_ = Aabb3f::empty();
};

} // namespace cyphys
