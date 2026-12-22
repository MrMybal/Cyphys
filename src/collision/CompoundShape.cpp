#include "cyphys/collision/CompoundShape.h"

#include <algorithm>
#include <utility>

#include "collision/BoxSweep.h"

namespace cyphys {

namespace {

constexpr uint32_t kTreeLeafSize = 4;
/// The tree halves the children at each level: 32 levels are more than a uint32_t of them.
constexpr int kTreeStackSize = 64;

} // namespace

CompoundShape::CompoundShape(std::vector<SubShape> children)
    : children_(std::move(children)) {
    flags_ = ShapeFlag_SimpleCollision;
    bounds_ = cyskalyr::Aabb::empty();
    childBounds_.reserve(children_.size());
    for (const auto& c : children_) {
        cyskalyr::Aabb cb = cyskalyr::Aabb::empty(); // empty (never overlaps) for null children
        if (c.shape) {
            cb = cyskalyr::transformed(c.localTransform, c.shape->localBounds());
            bounds_.expand(cb);
        }
        childBounds_.push_back(cb);
    }
    if (bounds_.isEmpty()) {
        bounds_ = cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {1.0f, 1.0f, 1.0f});
    }
    buildTree();
}

void CompoundShape::buildTree() {
    if (children_.size() <= kChildrenWithoutTree) {
        return;
    }
    treeChildren_.reserve(children_.size());
    std::vector<cyskalyr::Vec3> centers(children_.size(), cyskalyr::Vec3::zero());
    for (size_t i = 0; i < children_.size(); ++i) {
        if (children_[i].shape) {
            treeChildren_.push_back(static_cast<uint32_t>(i));
            const cyskalyr::Vec3 c = childBounds_[i].center();
            if (cyskalyr::isFinite(c)) { // a child without usable bounds must still have a place in the order
                centers[i] = c;
            }
        }
    }
    tree_.reserve(treeChildren_.size() / (kTreeLeafSize / 2) + 1);
    if (treeChildren_.empty()) {
        tree_.push_back(TreeNode{}); // children, but none with a shape: a leaf of nothing
        return;
    }
    (void)buildTreeNode(0u, static_cast<uint32_t>(treeChildren_.size()), centers);
}

// Halves the children at the median of their centres along the widest axis. Equal centres go by index, and the children
// of a leaf are put in order: the tree depends on the children only, not on how the standard library partitions.
uint32_t CompoundShape::buildTreeNode(uint32_t first, uint32_t count, const std::vector<cyskalyr::Vec3>& centers) {
    const uint32_t index = static_cast<uint32_t>(tree_.size());
    tree_.push_back(TreeNode{});
    const auto begin = treeChildren_.begin() + first;
    const auto end = begin + count;
    cyskalyr::Aabb bounds = cyskalyr::Aabb::empty();
    cyskalyr::Aabb around = cyskalyr::Aabb::empty(); // the centres
    for (auto it = begin; it != end; ++it) {
        bounds.expand(childBounds_[*it]);
        around.expand(centers[*it]);
    }
    tree_[index].bounds = bounds;
    if (count <= kTreeLeafSize) {
        std::sort(begin, end);
        tree_[index].first = first;
        tree_[index].count = count;
        return index;
    }
    const cyskalyr::Vec3 size = around.size();
    const cyskalyr::usize axis = (size.x >= size.y && size.x >= size.z) ? 0 : (size.y >= size.z ? 1 : 2);
    const uint32_t half = count / 2;
    std::nth_element(begin, begin + half, end, [&](uint32_t a, uint32_t b) {
        const float ca = centers[a][axis];
        const float cb = centers[b][axis];
        return (ca != cb) ? ca < cb : a < b;
    });
    (void)buildTreeNode(first, half, centers); // right after this node
    const uint32_t right = buildTreeNode(first + half, count - half, centers);
    tree_[index].first = right;
    tree_[index].count = 0;
    return index;
}

void CompoundShape::queryChildren(const cyskalyr::Aabb& box, FunctionRef<void(uint32_t child)> callback) const {
    if (tree_.empty()) {
        for (size_t i = 0; i < children_.size(); ++i) {
            if (children_[i].shape && cyskalyr::overlaps(childBounds_[i], box)) {
                callback(static_cast<uint32_t>(i));
            }
        }
        return;
    }
    uint32_t stack[kTreeStackSize];
    int sp = 0;
    stack[sp++] = 0u;
    while (sp > 0) {
        const uint32_t index = stack[--sp];
        const TreeNode& node = tree_[index];
        if (!cyskalyr::overlaps(node.bounds, box)) {
            continue;
        }
        if (node.count == 0u) {
            if (index + 1 < tree_.size()) { // not the leaf of nothing
                stack[sp++] = node.first;
                stack[sp++] = index + 1;
            }
            continue;
        }
        for (uint32_t k = 0; k < node.count; ++k) {
            const uint32_t child = treeChildren_[node.first + k];
            if (cyskalyr::overlaps(childBounds_[child], box)) {
                callback(child);
            }
        }
    }
}

void CompoundShape::castBoxLocal(
    const cyskalyr::Aabb& box,
    const cyskalyr::Vec3& displacement,
    float maxFraction,
    FunctionRef<float(uint32_t child)> callback) const {
    const BoxSweep sweep(box, displacement, BoxSweep::reachOf(bounds_));
    float best = maxFraction;
    const auto visit = [&](uint32_t child) {
        if (sweep.over(childBounds_[child], best).hit) {
            best = (cyskalyr::min)(best, callback(child));
        }
    };
    if (tree_.empty()) {
        for (size_t i = 0; i < children_.size(); ++i) {
            if (children_[i].shape) {
                visit(static_cast<uint32_t>(i));
            }
        }
        return;
    }
    struct StackItem {
        uint32_t node;
        float entry;
    };
    StackItem stack[kTreeStackSize];
    int sp = 0;
    if (const cyskalyr::RayInterval over = sweep.over(tree_[0].bounds, best); over.hit) {
        stack[sp++] = StackItem{0u, over.entry};
    }
    while (sp > 0) {
        const StackItem item = stack[--sp];
        if (item.entry > best) {
            continue;
        }
        const TreeNode& node = tree_[item.node];
        if (node.count == 0u) {
            if (item.node + 1 >= tree_.size()) {
                continue; // the leaf of nothing
            }
            StackItem near{item.node + 1, 0.0f};
            StackItem far{node.first, 0.0f};
            const cyskalyr::RayInterval overNear = sweep.over(tree_[near.node].bounds, best);
            const cyskalyr::RayInterval overFar = sweep.over(tree_[far.node].bounds, best);
            near.entry = overNear.entry;
            far.entry = overFar.entry;
            bool pushNear = overNear.hit;
            bool pushFar = overFar.hit;
            if (pushNear && pushFar && far.entry < near.entry) {
                std::swap(near, far);
                std::swap(pushNear, pushFar);
            }
            if (pushFar) stack[sp++] = far;
            if (pushNear) stack[sp++] = near;
            continue;
        }
        for (uint32_t k = 0; k < node.count; ++k) {
            visit(treeChildren_[node.first + k]);
        }
    }
}

MassProperties CompoundShape::computeMassProperties(float density) const noexcept {
    float totalMass = 0.0f;
    float totalVol = 0.0f;
    cyskalyr::Vec3 weightedCom = cyskalyr::Vec3::zero();

    for (const auto& c : children_) {
        if (!c.shape) {
            continue;
        }
        const MassProperties mp = c.shape->computeMassProperties(density);
        const cyskalyr::Vec3 childCom = cyskalyr::transformPoint(c.localTransform, mp.centerOfMass);
        totalMass += mp.mass;
        totalVol += mp.volume;
        weightedCom += childCom * mp.mass;
    }

    if (totalMass <= 1e-12f) {
        return MassProperties{};
    }

    const cyskalyr::Vec3 com = weightedCom / totalMass;
    cyskalyr::Mat3 totalInertia = cyskalyr::Mat3::zero();

    for (const auto& c : children_) {
        if (!c.shape) {
            continue;
        }
        const MassProperties mp = c.shape->computeMassProperties(density);
        const cyskalyr::Mat3 rot = cyskalyr::Mat3::fromQuat(c.localTransform.rotation);
        const cyskalyr::Mat3 rotI = rot * mp.inertia.matrix * cyskalyr::transpose(rot);
        const cyskalyr::Vec3 r = cyskalyr::transformPoint(c.localTransform, mp.centerOfMass) - com;
        const float rSq = cyskalyr::lengthSquared(r);
        // Parallel axis theorem: I_total += R*I*R^T + m * (|r|^2 * E - r * r^T)
        const cyskalyr::Mat3 outer{
            {r.x * r.x, r.y * r.x, r.z * r.x},
            {r.x * r.y, r.y * r.y, r.z * r.y},
            {r.x * r.z, r.y * r.z, r.z * r.z},
        };
        const cyskalyr::Mat3 shift = (cyskalyr::Mat3::fromScale({rSq, rSq, rSq}) - outer) * mp.mass;
        totalInertia = totalInertia + rotI + shift;
    }

    return MassProperties{totalMass, totalVol, com, InertiaTensor{totalInertia}};
}

bool CompoundShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend simdBackend,
    const LocalAlphaTestFn& alphaTest) const {
    bool hit = false;
    float bestT = maxT;
    LocalRayHit bestHit{};

    const auto cast = [&](uint32_t i) {
        const auto& c = children_[i];
        const cyskalyr::Vec3 localO = cyskalyr::inverseTransformPoint(c.localTransform, origin);
        const cyskalyr::Vec3 localD = cyskalyr::inverseTransformDirection(c.localTransform, dir);
        LocalRayHit childHit{};
        if (c.shape->raycastLocal(localO, localD, bestT, childHit, simdBackend, alphaTest)) {
            if (childHit.t < bestT || (childHit.t == bestT && (!hit || i > bestHit.childIndex))) {
                bestT = childHit.t;
                bestHit = childHit;
                bestHit.normal = cyskalyr::normalizeOr(cyskalyr::transformDirection(c.localTransform, childHit.normal), cyskalyr::Vec3::unitZ(), 1e-6f);
                // Keep the leaf feature (triangle index / hull face) and its material slot from the child;
                // the child index is reported separately (outermost compound wins for nested compounds).
                bestHit.subIndex = childHit.subIndex;
                bestHit.childIndex = i;
                hit = true;
            }
        }
        return bestT;
    };
    if (tree_.empty()) { // a few children: their own test says no as quickly as their bounds
        for (size_t i = 0; i < children_.size(); ++i) {
            if (children_[i].shape) {
                (void)cast(static_cast<uint32_t>(i));
            }
        }
    } else {
        castBoxLocal(cyskalyr::Aabb::fromPoint(origin), dir, maxT, cast);
    }

    if (hit) {
        outHit = bestHit;
    }
    return hit;
}

} // namespace cyphys
