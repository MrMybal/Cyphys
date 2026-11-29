#pragma once

#include "cyphys/collision/FunctionRef.h"
#include "cyphys/collision/Shape.h"

#include <cstdint>
#include <vector>

namespace cyphys {

/// One heightfield triangle in shape-local space.
struct HeightFieldTriangle {
    Vec3 v[3];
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

    /// Enumerates triangles overlapping queryBox (cell x/z range, row-major): callback(v0, v1, v2, triId).
    void queryAabbLocal(
        const Aabb3f& queryBox,
        FunctionRef<void(const Vec3&, const Vec3&, const Vec3&, uint32_t)> callback) const;

    /// Same enumeration, with the per-triangle anti-ghost active-edge mask.
    void queryTrianglesLocal(const Aabb3f& queryBox, FunctionRef<void(const HeightFieldTriangle&)> callback) const;

    /// Builds triangle `which` (0 or 1) of cell (ix, iz), including its active-edge mask.
    [[nodiscard]] HeightFieldTriangle cellTriangle(uint32_t ix, uint32_t iz, uint32_t which) const noexcept;

    /// Exact brute-force reference raycast over every triangle (for regression testing).
    [[nodiscard]] bool raycastBruteForceLocal(
        const Vec3& origin,
        const Vec3& dir,
        float maxT,
        LocalRayHit& outHit) const;

private:
    [[nodiscard]] Vec3 gridPoint(int64_t ix, int64_t iz) const noexcept;
    [[nodiscard]] uint8_t computeActiveEdges(uint32_t ix, uint32_t iz, uint32_t which) const noexcept;

    uint32_t width_ = 0;
    uint32_t height_ = 0;
    float cellSizeX_ = 1.0f;
    float cellSizeZ_ = 1.0f;
    std::vector<float> samples_;
    Aabb3f bounds_ = Aabb3f::empty();
};

} // namespace cyphys
