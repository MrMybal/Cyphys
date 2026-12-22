#pragma once

#include "cyphys/collision/FunctionRef.h"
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

    /// Enumerates the children (never a null one) whose bounds overlap `box`, in the compound frame. Up to
    /// kChildrenWithoutTree children they come in order; beyond, in the order of the tree built with the shape, always
    /// the same. Never allocates.
    void queryChildren(const cyskalyr::Aabb& box, FunctionRef<void(uint32_t child)> callback) const;

    /// Enumerates the children whose bounds a box meets when it moves by `displacement`, the nearest first where there
    /// is a tree. See TriangleMeshShape::castBoxLocal. A box without size makes it a ray, and with a unit displacement
    /// the fractions are distances.
    void castBoxLocal(
        const cyskalyr::Aabb& box,
        const cyskalyr::Vec3& displacement,
        float maxFraction,
        FunctionRef<float(uint32_t child)> callback) const;

    /// Below that many children, looking at all of them is quicker than a tree.
    static constexpr size_t kChildrenWithoutTree = 16;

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
    /// A node of the tree of the children: a leaf holds treeChildren_[first, first + count); a node with count == 0 has
    /// its left child right after itself, and the right one at `first`.
    struct TreeNode {
        cyskalyr::Aabb bounds;
        uint32_t first = 0;
        uint32_t count = 0;
    };
    void buildTree();
    uint32_t buildTreeNode(uint32_t first, uint32_t count, const std::vector<cyskalyr::Vec3>& centers);

    std::vector<SubShape> children_;
    std::vector<cyskalyr::Aabb> childBounds_;
    std::vector<TreeNode> tree_; ///< empty up to kChildrenWithoutTree children
    std::vector<uint32_t> treeChildren_;
    cyskalyr::Aabb bounds_ = cyskalyr::Aabb::empty();
};

} // namespace cyphys
