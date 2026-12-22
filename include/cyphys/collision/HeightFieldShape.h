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
    /// convex ridge (dihedral angle test, like the mesh cooker); the edges of the terrain and of its holes always are.
    uint8_t activeEdges = 0x7u;
};

class HeightFieldShape final : public Shape {
public:
    HeightFieldShape() noexcept {
        flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
    }

    /// The material of a cell that is not there: nothing touches it, rays go through.
    static constexpr uint16_t kHole = 0xFFFFu;

    /// A grid of width x height samples in the local XY plane, heights along +Z (cm). Sample (ix, iy) is
    /// samples[iy * width + ix] at (ix * cellSizeX, iy * cellSizeY, height). Cell sizes in cm.
    /// `cellMaterials`, when given, has one material slot per cell, or kHole: (width - 1) * (height - 1) of them, that
    /// of cell (ix, iy), whose lowest corner is sample (ix, iy), at iy * (width - 1) + ix. Without it every cell is
    /// there, of material 0. With another size the shape is empty, as with too few samples.
    HeightFieldShape(
        uint32_t width,
        uint32_t height,
        float cellSizeX,
        float cellSizeY,
        std::vector<float> samples,
        std::vector<uint16_t> cellMaterials = {});

    [[nodiscard]] uint32_t gridWidth() const noexcept { return width_; }
    [[nodiscard]] uint32_t gridHeight() const noexcept { return height_; }
    [[nodiscard]] float cellSizeX() const noexcept { return cellSizeX_; }
    [[nodiscard]] float cellSizeY() const noexcept { return cellSizeY_; }
    [[nodiscard]] const std::vector<float>& samples() const noexcept { return samples_; }

    /// One per cell, or empty when every cell is there and of material 0.
    [[nodiscard]] const std::vector<uint16_t>& cellMaterials() const noexcept { return cellMaterials_; }

    [[nodiscard]] float sampleAt(uint32_t ix, uint32_t iy) const noexcept;
    /// Height (Z) of the surface above local (x, y), cm. Over a hole, what it would be without the hole.
    [[nodiscard]] float interpolateHeight(float x, float y) const noexcept;

    /// The material slot of a cell of the grid, or kHole.
    [[nodiscard]] uint16_t cellMaterial(uint32_t ix, uint32_t iy) const noexcept {
        return cellMaterials_.empty() ? uint16_t{0} : cellMaterials_[static_cast<size_t>(iy) * (width_ - 1) + ix];
    }
    [[nodiscard]] bool isHole(uint32_t ix, uint32_t iy) const noexcept { return cellMaterial(ix, iy) == kHole; }
    /// The material slot of the cell above or below local (x, y): kHole over a hole and outside of the grid.
    [[nodiscard]] uint16_t materialAt(float x, float y) const noexcept;
    /// The material slot of a triangle, by its id (HeightFieldTriangle::triId, RaycastHit::subIndex).
    [[nodiscard]] uint16_t triangleMaterial(uint32_t triId) const noexcept {
        return cellMaterials_.empty() ? uint16_t{0} : cellMaterials_[triId / 2u];
    }
    [[nodiscard]] bool hasHoles() const noexcept { return hasHoles_; }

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
    /// Each triangle faces up: cross(v1 - v0, v2 - v0) points to +Z. No query gives the triangles of a hole.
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

    /// Builds triangle `which` (0 or 1) of cell (ix, iy), including its active-edge mask (hole or not: see isHole).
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
    void computeBounds();

    uint32_t width_ = 0;
    uint32_t height_ = 0;
    float cellSizeX_ = 100.0f;
    float cellSizeY_ = 100.0f;
    std::vector<float> samples_;
    std::vector<uint16_t> cellMaterials_;
    bool hasHoles_ = false;
    cyskalyr::Aabb bounds_ = cyskalyr::Aabb::empty();
};

} // namespace cyphys
