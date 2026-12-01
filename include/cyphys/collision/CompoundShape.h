#pragma once

#include "cyphys/collision/Shape.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <cstdint>
#include <memory>
#include <vector>

namespace cyphys {

struct SubShape {
    std::shared_ptr<const Shape> shape;
    cyskalyr::RigidTransform localTransform = cyskalyr::RigidTransform::identity();
    uint32_t userTag = 0;
};

class CompoundShape final : public Shape {
public:
    CompoundShape() noexcept { flags_ = ShapeFlag_SimpleCollision; }
    explicit CompoundShape(std::vector<SubShape> children);

    [[nodiscard]] const std::vector<SubShape>& children() const noexcept { return children_; }
    /// Bounds of child i in the compound frame (precomputed; used to cull children before narrow phase).
    [[nodiscard]] const cyskalyr::Aabb& childBounds(size_t i) const noexcept { return childBounds_[i]; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Compound; }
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

private:
    std::vector<SubShape> children_;
    std::vector<cyskalyr::Aabb> childBounds_;
    cyskalyr::Aabb bounds_ = cyskalyr::Aabb::empty();
};

} // namespace cyphys
