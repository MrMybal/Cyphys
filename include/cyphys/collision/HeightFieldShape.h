#pragma once

#include "cyphys/collision/FunctionRef.h"
#include "cyphys/collision/Shape.h"

#include <cstdint>
#include <vector>

namespace cyphys {

/// One heightfield triangle in shape-local space.
struct HeightFieldTriangle {
    cyskalyr::Vec3 v[3]{};
    uint32_t triId = 0;
    /// Anti-ghost mask (bit 0: edge v0-v1, bit 1: v1-v2, bit 2: v2-v0). An internal edge is active only on a
    /// convex ridge (dihedral angle test, like the mesh cooker); terrain border edges are always active.
    uint8_t activeEdges = 0x7u;
};

class HeightFieldShape final : public Shape {
public:
    HeightFieldShape() noexcept {
        flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
    }

    /// A grid of width x height samples in the local XY plane, heights along +Z (cm). Sample (ix, iy) is
    /// samples[iy * width + ix] at (ix * cellSizeX, iy * cellSizeY, height). Cell sizes in cm.
    HeightFieldShape(
        uint32_t width,
        uint32_t height,
        float cellSizeX,
        float cellSizeY,
        std::vector<float> samples);

    [[nodiscard]] uint32_t gridWidth() const noexcept { return width_; }
    [[nodiscard]] uint32_t gridHeight() const noexcept { return height_; }
    [[nodiscard]] float cellSizeX() const noexcept { return cellSizeX_; }
    [[nodiscard]] float cellSizeY() const noexcept { return cellSizeY_; }
    [[nodiscard]] const std::vector<float>& samples() const noexcept { return samples_; }

    [[nodiscard]] float sampleAt(uint32_t ix, uint32_t iy) const noexcept;
    /// Height (Z) of the surface above local (x, y), cm.
    [[nodiscard]] float interpolateHeight(float x, float y) const noexcept;

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::HeightField; }
    [[nodiscard]] bool isConvex() const noexcept override { return false; }
    [[nodiscard]] cyskalyr::Aabb localBounds() const noexcept override { return bounds_; }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

    /// Enumerates triangles overlapping queryBox (cell x/y range, row-major): callback(v0, v1, v2, triId).
    /// Each triangle faces up: cross(v1 - v0, v2 - v0) points to +Z.
    void queryAabbLocal(
        const cyskalyr::Aabb& queryBox,
        FunctionRef<void(const cyskalyr::Vec3&, const cyskalyr::Vec3&, const cyskalyr::Vec3&, uint32_t)> callback) const;

    /// Enumerates the triangles of the cells a box meets when it moves by `displacement`, from the start to the end of
    /// the move: callback(v0, v1, v2, triId) returns the fraction of the displacement beyond which nothing matters any
    /// more (the best hit so far; maxFraction to go on). See TriangleMeshShape::castBoxLocal.
    void castBoxLocal(
        const cyskalyr::Aabb& box,
        const cyskalyr::Vec3& displacement,
        float maxFraction,
        FunctionRef<float(const cyskalyr::Vec3&, const cyskalyr::Vec3&, const cyskalyr::Vec3&, uint32_t)> callback) const;

    /// Same enumeration as queryAabbLocal, with the per-triangle anti-ghost active-edge mask.
    void queryTrianglesLocal(const cyskalyr::Aabb& queryBox, FunctionRef<void(const HeightFieldTriangle&)> callback) const;

    /// Builds triangle `which` (0 or 1) of cell (ix, iy), including its active-edge mask.
    [[nodiscard]] HeightFieldTriangle cellTriangle(uint32_t ix, uint32_t iy, uint32_t which) const noexcept;

    /// Exact brute-force reference raycast over every triangle (for regression testing).
    [[nodiscard]] bool raycastBruteForceLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit) const;

private:
    [[nodiscard]] cyskalyr::Vec3 gridPoint(int64_t ix, int64_t iy) const noexcept;
    [[nodiscard]] uint8_t computeActiveEdges(uint32_t ix, uint32_t iy, uint32_t which) const noexcept;

    uint32_t width_ = 0;
    uint32_t height_ = 0;
    float cellSizeX_ = 100.0f;
    float cellSizeY_ = 100.0f;
    std::vector<float> samples_;
    cyskalyr::Aabb bounds_ = cyskalyr::Aabb::empty();
};

} // namespace cyphys
