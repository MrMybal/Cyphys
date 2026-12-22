#include <CyInsightLib/Macros.hpp>
#include "cyphys/collision/BroadPhase.h"

#include <cyskalyr/geom/Intersections.h>
#include <cyskalyr/geom/Ray.h>

#include "cyphys/core/JobSystem.h"
#include "cyphys/world/SavedState.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>

namespace cyphys {

int32_t Dbvt::allocateNode() {
    if (freeList_ != kNullNode) {
        const int32_t id = freeList_;
        freeList_ = nodes_[static_cast<size_t>(id)].nextFree;
        nodes_[static_cast<size_t>(id)] = Node{};
        nodes_[static_cast<size_t>(id)].height = 0;
        return id;
    }
    const int32_t id = static_cast<int32_t>(nodes_.size());
    Node n{};
    n.height = 0;
    nodes_.push_back(n);
    return id;
}

void Dbvt::freeNode(int32_t nodeId) {
    Node& n = nodes_[static_cast<size_t>(nodeId)];
    n.parent = kNullNode;
    n.left = kNullNode;
    n.right = kNullNode;
    n.height = -1;
    n.bodyId = BodyId::invalid();
    n.nextFree = freeList_;
    freeList_ = nodeId;
}

int32_t Dbvt::insert(BodyId id, const cyskalyr::DAabb& bounds) {
    return insertFat(id, cyskalyr::inflated(bounds, kFatMargin));
}

int32_t Dbvt::insertFat(BodyId id, const cyskalyr::DAabb& fatBounds) {
    const int32_t leaf = allocateNode();
    Node& n = nodes_[static_cast<size_t>(leaf)];
    n.bounds = fatBounds;
    n.bodyId = id;
    n.height = 0;
    insertLeaf(leaf);
    ++leafCount_;
    return leaf;
}

void Dbvt::remove(int32_t proxyId) {
    if (proxyId < 0 || static_cast<size_t>(proxyId) >= nodes_.size()) {
        return;
    }
    removeLeaf(proxyId);
    freeNode(proxyId);
    if (leafCount_ > 0) {
        --leafCount_;
    }
}

namespace {

/// Fat bounds of a proxy: `bounds` inflated by the margin and stretched along twice the predicted displacement.
cyskalyr::DAabb fattened(const cyskalyr::DAabb& bounds, double margin, const cyskalyr::DVec3& displacement) noexcept {
    cyskalyr::DAabb fat = cyskalyr::inflated(bounds, margin);
    const cyskalyr::DVec3 pred = displacement * 2.0;
    if (pred.x < 0.0) fat.lower.x += pred.x; else fat.upper.x += pred.x;
    if (pred.y < 0.0) fat.lower.y += pred.y; else fat.upper.y += pred.y;
    if (pred.z < 0.0) fat.lower.z += pred.z; else fat.upper.z += pred.z;
    return fat;
}

} // namespace

bool Dbvt::update(int32_t proxyId, const cyskalyr::DAabb& newBounds, const cyskalyr::DVec3& displacement) {
    Node& n = nodes_[static_cast<size_t>(proxyId)];
    if (cyskalyr::contains(n.bounds, newBounds)) {
        return false;
    }
    setFatBounds(proxyId, fattened(newBounds, kFatMargin, displacement), false);
    return true;
}

bool Dbvt::enlarge(int32_t proxyId, const cyskalyr::DAabb& newBounds, const cyskalyr::DVec3& displacement) {
    Node& n = nodes_[static_cast<size_t>(proxyId)];
    if (cyskalyr::contains(n.bounds, newBounds)) {
        return false;
    }
    setFatBounds(proxyId, fattened(newBounds, kFatMargin, displacement), true);
    return true;
}

void Dbvt::setFatBounds(int32_t proxyId, const cyskalyr::DAabb& fatBounds, bool widenOnly) {
    if (widenOnly) {
        nodes_[static_cast<size_t>(proxyId)].bounds = fatBounds;
        widenAncestors(proxyId);
    } else {
        removeLeaf(proxyId);
        nodes_[static_cast<size_t>(proxyId)].bounds = fatBounds;
        insertLeaf(proxyId);
    }
    ++reinsertions_;
}

void Dbvt::widenAncestors(int32_t leaf) {
    const cyskalyr::DAabb fat = nodes_[static_cast<size_t>(leaf)].bounds;
    for (int32_t p = nodes_[static_cast<size_t>(leaf)].parent; p != kNullNode;) {
        Node& pn = nodes_[static_cast<size_t>(p)];
        if (cyskalyr::contains(pn.bounds, fat)) break; // every ancestor above already covers it
        pn.bounds = cyskalyr::merged(pn.bounds, fat);
        p = pn.parent;
    }
}

void Dbvt::insertLeaf(int32_t leaf) {
    if (root_ == kNullNode) {
        root_ = leaf;
        nodes_[static_cast<size_t>(root_)].parent = kNullNode;
        return;
    }

    const cyskalyr::DAabb leafAabb = nodes_[static_cast<size_t>(leaf)].bounds;
    int32_t index = root_;
    while (!nodes_[static_cast<size_t>(index)].isLeaf()) {
        const int32_t left = nodes_[static_cast<size_t>(index)].left;
        const int32_t right = nodes_[static_cast<size_t>(index)].right;

        const double area = nodes_[static_cast<size_t>(index)].bounds.surfaceArea();
        const cyskalyr::DAabb combined = cyskalyr::merged(nodes_[static_cast<size_t>(index)].bounds, leafAabb);
        const double combinedArea = combined.surfaceArea();

        const double cost = 2.0 * combinedArea;
        const double inheritanceCost = 2.0 * (combinedArea - area);

        const auto childCost = [&](int32_t child) {
            const cyskalyr::DAabb m = cyskalyr::merged(leafAabb, nodes_[static_cast<size_t>(child)].bounds);
            if (nodes_[static_cast<size_t>(child)].isLeaf()) {
                return m.surfaceArea() + inheritanceCost;
            }
            return (m.surfaceArea() - nodes_[static_cast<size_t>(child)].bounds.surfaceArea()) + inheritanceCost;
        };

        const double costL = childCost(left);
        const double costR = childCost(right);
        if (cost < costL && cost < costR) {
            break;
        }
        index = (costL < costR) ? left : right;
    }

    const int32_t sibling = index;
    const int32_t oldParent = nodes_[static_cast<size_t>(sibling)].parent;
    const int32_t newParent = allocateNode();
    nodes_[static_cast<size_t>(newParent)].parent = oldParent;
    nodes_[static_cast<size_t>(newParent)].bounds = cyskalyr::merged(leafAabb, nodes_[static_cast<size_t>(sibling)].bounds);
    nodes_[static_cast<size_t>(newParent)].height = nodes_[static_cast<size_t>(sibling)].height + 1;

    if (oldParent != kNullNode) {
        if (nodes_[static_cast<size_t>(oldParent)].left == sibling) {
            nodes_[static_cast<size_t>(oldParent)].left = newParent;
        } else {
            nodes_[static_cast<size_t>(oldParent)].right = newParent;
        }
    } else {
        root_ = newParent;
    }

    nodes_[static_cast<size_t>(newParent)].left = sibling;
    nodes_[static_cast<size_t>(newParent)].right = leaf;
    nodes_[static_cast<size_t>(sibling)].parent = newParent;
    nodes_[static_cast<size_t>(leaf)].parent = newParent;

    int32_t walk = nodes_[static_cast<size_t>(leaf)].parent;
    while (walk != kNullNode) {
        walk = balance(walk);
        const int32_t l = nodes_[static_cast<size_t>(walk)].left;
        const int32_t r = nodes_[static_cast<size_t>(walk)].right;
        nodes_[static_cast<size_t>(walk)].height = 1 + (std::max)(nodes_[static_cast<size_t>(l)].height, nodes_[static_cast<size_t>(r)].height);
        nodes_[static_cast<size_t>(walk)].bounds = cyskalyr::merged(nodes_[static_cast<size_t>(l)].bounds, nodes_[static_cast<size_t>(r)].bounds);
        walk = nodes_[static_cast<size_t>(walk)].parent;
    }
}

void Dbvt::removeLeaf(int32_t leaf) {
    if (leaf == root_) {
        root_ = kNullNode;
        return;
    }

    const int32_t parent = nodes_[static_cast<size_t>(leaf)].parent;
    const int32_t grandParent = nodes_[static_cast<size_t>(parent)].parent;
    const int32_t sibling = (nodes_[static_cast<size_t>(parent)].left == leaf)
        ? nodes_[static_cast<size_t>(parent)].right
        : nodes_[static_cast<size_t>(parent)].left;

    if (grandParent != kNullNode) {
        if (nodes_[static_cast<size_t>(grandParent)].left == parent) {
            nodes_[static_cast<size_t>(grandParent)].left = sibling;
        } else {
            nodes_[static_cast<size_t>(grandParent)].right = sibling;
        }
        nodes_[static_cast<size_t>(sibling)].parent = grandParent;
        freeNode(parent);

        int32_t walk = grandParent;
        while (walk != kNullNode) {
            walk = balance(walk);
            const int32_t l = nodes_[static_cast<size_t>(walk)].left;
            const int32_t r = nodes_[static_cast<size_t>(walk)].right;
            nodes_[static_cast<size_t>(walk)].height = 1 + (std::max)(nodes_[static_cast<size_t>(l)].height, nodes_[static_cast<size_t>(r)].height);
            nodes_[static_cast<size_t>(walk)].bounds = cyskalyr::merged(nodes_[static_cast<size_t>(l)].bounds, nodes_[static_cast<size_t>(r)].bounds);
            walk = nodes_[static_cast<size_t>(walk)].parent;
        }
    } else {
        root_ = sibling;
        nodes_[static_cast<size_t>(sibling)].parent = kNullNode;
        freeNode(parent);
    }
}

int32_t Dbvt::balance(int32_t iA) {
    Node& A = nodes_[static_cast<size_t>(iA)];
    if (A.isLeaf() || A.height < 2) {
        return iA;
    }
    const int32_t iB = A.left;
    const int32_t iC = A.right;
    Node& B = nodes_[static_cast<size_t>(iB)];
    Node& C = nodes_[static_cast<size_t>(iC)];
    const int32_t bal = C.height - B.height;

    if (bal > 1) {
        const int32_t iF = C.left;
        const int32_t iG = C.right;
        Node& F = nodes_[static_cast<size_t>(iF)];
        Node& G = nodes_[static_cast<size_t>(iG)];

        C.left = iA;
        C.parent = A.parent;
        A.parent = iC;
        if (C.parent != kNullNode) {
            if (nodes_[static_cast<size_t>(C.parent)].left == iA) {
                nodes_[static_cast<size_t>(C.parent)].left = iC;
            } else {
                nodes_[static_cast<size_t>(C.parent)].right = iC;
            }
        } else {
            root_ = iC;
        }

        if (F.height > G.height) {
            C.right = iF;
            A.right = iG;
            G.parent = iA;
            A.bounds = cyskalyr::merged(B.bounds, G.bounds);
            C.bounds = cyskalyr::merged(A.bounds, F.bounds);
            A.height = 1 + (std::max)(B.height, G.height);
            C.height = 1 + (std::max)(A.height, F.height);
        } else {
            C.right = iG;
            A.right = iF;
            F.parent = iA;
            A.bounds = cyskalyr::merged(B.bounds, F.bounds);
            C.bounds = cyskalyr::merged(A.bounds, G.bounds);
            A.height = 1 + (std::max)(B.height, F.height);
            C.height = 1 + (std::max)(A.height, G.height);
        }
        return iC;
    }

    if (bal < -1) {
        const int32_t iD = B.left;
        const int32_t iE = B.right;
        Node& D = nodes_[static_cast<size_t>(iD)];
        Node& E = nodes_[static_cast<size_t>(iE)];

        B.left = iA;
        B.parent = A.parent;
        A.parent = iB;
        if (B.parent != kNullNode) {
            if (nodes_[static_cast<size_t>(B.parent)].left == iA) {
                nodes_[static_cast<size_t>(B.parent)].left = iB;
            } else {
                nodes_[static_cast<size_t>(B.parent)].right = iB;
            }
        } else {
            root_ = iB;
        }

        if (D.height > E.height) {
            B.right = iD;
            A.left = iE;
            E.parent = iA;
            A.bounds = cyskalyr::merged(C.bounds, E.bounds);
            B.bounds = cyskalyr::merged(A.bounds, D.bounds);
            A.height = 1 + (std::max)(C.height, E.height);
            B.height = 1 + (std::max)(A.height, D.height);
        } else {
            B.right = iE;
            A.left = iD;
            D.parent = iA;
            A.bounds = cyskalyr::merged(C.bounds, D.bounds);
            B.bounds = cyskalyr::merged(A.bounds, E.bounds);
            A.height = 1 + (std::max)(C.height, D.height);
            B.height = 1 + (std::max)(A.height, E.height);
        }
        return iB;
    }

    return iA;
}

// The tree is AVL-balanced (height <= 1.44 log2(n)), so a 256-entry DFS stack cannot overflow in practice;
// should it ever, the remaining subtree is walked recursively instead of being silently dropped.
void Dbvt::queryAabb(const cyskalyr::DAabb& box, FunctionRef<void(BodyId)> callback) const {
    if (root_ == kNullNode) {
        return;
    }
    const cyskalyr::DAabb query = box;
    auto recurse = [&](auto& self, int32_t idx) -> void {
        const Node& n = nodes_[static_cast<size_t>(idx)];
        if (!cyskalyr::overlaps(n.bounds, query)) return;
        if (n.isLeaf()) {
            callback(n.bodyId);
            return;
        }
        self(self, n.left);
        self(self, n.right);
    };
    int32_t stack[256];
    int sp = 0;
    stack[sp++] = root_;
    while (sp > 0) {
        const int32_t idx = stack[--sp];
        const Node& n = nodes_[static_cast<size_t>(idx)];
        if (!cyskalyr::overlaps(n.bounds, query)) {
            continue;
        }
        if (n.isLeaf()) {
            callback(n.bodyId);
        } else if (sp + 2 <= 256) {
            stack[sp++] = n.left;
            stack[sp++] = n.right;
        } else {
            recurse(recurse, n.left);
            recurse(recurse, n.right);
        }
    }
}

void Dbvt::queryRay(
    const cyskalyr::DVec3& origin,
    const cyskalyr::DVec3& dir,
    double maxT,
    FunctionRef<void(BodyId, double tMin)> callback) const {
    if (root_ == kNullNode) {
        return;
    }
    // The divisions once per ray; +infinity where the direction is zero. The direction is unit to f32
    // precision (normalised in f32), not to the f64 tolerance DRay's constructor checks: set the members.
    cyskalyr::DRay ray;
    ray.origin = origin;
    ray.direction = dir;
    const cyskalyr::DRaySlabs slabs = cyskalyr::raySlabs(ray);

    auto recurse = [&](auto& self, int32_t idx) -> void {
        const Node& n = nodes_[static_cast<size_t>(idx)];
        const cyskalyr::DRayInterval span = cyskalyr::intersect(slabs, n.bounds, maxT);
        if (!span.hit) return;
        if (n.isLeaf()) {
            callback(n.bodyId, span.entry);
            return;
        }
        self(self, n.left);
        self(self, n.right);
    };
    int32_t stack[256];
    int sp = 0;
    stack[sp++] = root_;
    while (sp > 0) {
        const int32_t idx = stack[--sp];
        const Node& n = nodes_[static_cast<size_t>(idx)];
        const cyskalyr::DRayInterval span = cyskalyr::intersect(slabs, n.bounds, maxT);
        if (!span.hit) {
            continue;
        }
        if (n.isLeaf()) {
            callback(n.bodyId, span.entry);
        } else if (sp + 2 <= 256) {
            stack[sp++] = n.left;
            stack[sp++] = n.right;
        } else {
            recurse(recurse, n.left);
            recurse(recurse, n.right);
        }
    }
}

void Dbvt::queryAabbProxies(const cyskalyr::DAabb& box, FunctionRef<void(int32_t)> callback) const {
    if (root_ == kNullNode) {
        return;
    }
    auto recurse = [&](auto& self, int32_t idx) -> void {
        const Node& n = nodes_[static_cast<size_t>(idx)];
        if (!cyskalyr::overlaps(n.bounds, box)) return;
        if (n.isLeaf()) {
            callback(idx);
            return;
        }
        self(self, n.left);
        self(self, n.right);
    };
    int32_t stack[256];
    int sp = 0;
    stack[sp++] = root_;
    while (sp > 0) {
        const int32_t idx = stack[--sp];
        const Node& n = nodes_[static_cast<size_t>(idx)];
        if (!cyskalyr::overlaps(n.bounds, box)) {
            continue;
        }
        if (n.isLeaf()) {
            callback(idx);
        } else if (sp + 2 <= 256) {
            stack[sp++] = n.left;
            stack[sp++] = n.right;
        } else {
            recurse(recurse, n.left);
            recurse(recurse, n.right);
        }
    }
}

template <typename Meets>
void Dbvt::walkClosest(
    double maxT,
    Meets&& meets,
    FunctionRef<double(BodyId, double tMin)> callback) const {
    if (root_ == kNullNode) {
        return;
    }
    double best = maxT;
    struct Entry {
        int32_t node;
        double t;
    };
    // Depth-first, nearest child first. A node is skipped when it enters beyond the best hit so far.
    auto recurse = [&](auto& self, int32_t idx, double entry) -> void {
        if (entry > best) return;
        const Node& n = nodes_[static_cast<size_t>(idx)];
        if (n.isLeaf()) {
            best = (std::min)(best, callback(n.bodyId, entry));
            return;
        }
        const cyskalyr::DRayInterval l = meets(nodes_[static_cast<size_t>(n.left)].bounds);
        const cyskalyr::DRayInterval r = meets(nodes_[static_cast<size_t>(n.right)].bounds);
        if (l.hit && r.hit) {
            if (r.entry < l.entry) {
                self(self, n.right, r.entry);
                self(self, n.left, l.entry);
            } else {
                self(self, n.left, l.entry);
                self(self, n.right, r.entry);
            }
        } else if (l.hit) {
            self(self, n.left, l.entry);
        } else if (r.hit) {
            self(self, n.right, r.entry);
        }
    };
    const cyskalyr::DRayInterval rootSpan = meets(nodes_[static_cast<size_t>(root_)].bounds);
    if (!rootSpan.hit) {
        return;
    }
    Entry stack[256];
    int sp = 0;
    stack[sp++] = Entry{root_, rootSpan.entry};
    while (sp > 0) {
        const Entry e = stack[--sp];
        if (e.t > best) {
            continue;
        }
        const Node& n = nodes_[static_cast<size_t>(e.node)];
        if (n.isLeaf()) {
            best = (std::min)(best, callback(n.bodyId, e.t));
            continue;
        }
        const cyskalyr::DRayInterval l = meets(nodes_[static_cast<size_t>(n.left)].bounds);
        const cyskalyr::DRayInterval r = meets(nodes_[static_cast<size_t>(n.right)].bounds);
        if (sp + 2 > 256) {
            if (l.hit) recurse(recurse, n.left, l.entry);
            if (r.hit) recurse(recurse, n.right, r.entry);
            continue;
        }
        // Push the farther child first so the nearer one is visited first.
        if (l.hit && r.hit) {
            if (r.entry < l.entry) {
                stack[sp++] = Entry{n.left, l.entry};
                stack[sp++] = Entry{n.right, r.entry};
            } else {
                stack[sp++] = Entry{n.right, r.entry};
                stack[sp++] = Entry{n.left, l.entry};
            }
        } else if (l.hit) {
            stack[sp++] = Entry{n.left, l.entry};
        } else if (r.hit) {
            stack[sp++] = Entry{n.right, r.entry};
        }
    }
}

void Dbvt::queryRayClosest(
    const cyskalyr::DVec3& origin,
    const cyskalyr::DVec3& dir,
    double maxT,
    FunctionRef<double(BodyId, double tMin)> callback) const {
    cyskalyr::DRay ray;
    ray.origin = origin;
    ray.direction = dir;
    const cyskalyr::DRaySlabs slabs = cyskalyr::raySlabs(ray);
    walkClosest(maxT, [&](const cyskalyr::DAabb& node) { return cyskalyr::intersect(slabs, node, maxT); }, callback);
}

void Dbvt::queryBoxCastClosest(
    const cyskalyr::DAabb& box,
    const cyskalyr::DVec3& displacement,
    double maxFraction,
    FunctionRef<double(BodyId, double tMin)> callback) const {
    const cyskalyr::DVec3 half = box.extents();
    const cyskalyr::DVec3 move = displacement * maxFraction;
    const cyskalyr::DVec3 size = box.size();
    if (cyskalyr::abs(move.x) <= size.x && cyskalyr::abs(move.y) <= size.y && cyskalyr::abs(move.z) <= size.z) {
        // A short move (a step of a character): the box around it is hardly larger than the path, and simpler to test.
        cyskalyr::DAabb around = box;
        around.expand(cyskalyr::DAabb{box.lower + move, box.upper + move});
        queryAabb(around, [&](BodyId id) { (void)callback(id, 0.0); });
        return;
    }
    // The moving box meets a node when the path of its centre meets the node grown by its half size.
    cyskalyr::DRay path;
    path.origin = box.center();
    path.direction = displacement; // distances along it are fractions of the displacement
    const cyskalyr::DRaySlabs slabs = cyskalyr::raySlabs(path);
    walkClosest(
        maxFraction,
        [&](const cyskalyr::DAabb& node) {
            return cyskalyr::intersect(slabs, cyskalyr::DAabb{node.lower - half, node.upper + half}, maxFraction);
        },
        callback);
}

void Dbvt::rebuild() {
    if (root_ == kNullNode || leafCount_ < 3) {
        return;
    }
    // Leaves in proxy order (the tree's own history plays no part), internal nodes freed.
    buildScratch_.clear();
    buildScratch_.reserve(leafCount_);
    for (size_t i = 0; i < nodes_.size(); ++i) {
        const Node& n = nodes_[i];
        if (n.height < 0) continue;
        if (n.isLeaf()) {
            buildScratch_.push_back(BuildLeaf{n.bounds, n.bounds.surfaceArea(), static_cast<int32_t>(i)});
        }
    }
    for (size_t i = nodes_.size(); i-- > 0;) {
        const Node& n = nodes_[i];
        if (n.height >= 0 && !n.isLeaf()) {
            freeNode(static_cast<int32_t>(i));
        }
    }
    root_ = buildRange(buildScratch_.data(), buildScratch_.size(), 0);
    nodes_[static_cast<size_t>(root_)].parent = kNullNode;
    reinsertions_ = 0;
}

int32_t Dbvt::buildRange(BuildLeaf* leaves, size_t count, int depth) {
    if (count == 1) {
        Node& leaf = nodes_[static_cast<size_t>(leaves[0].leaf)];
        leaf.height = 0;
        return leaves[0].leaf;
    }
    cyskalyr::DAabb total = leaves[0].bounds;
    cyskalyr::DAabb centres{};
    for (size_t i = 0; i < count; ++i) {
        const cyskalyr::DAabb& b = leaves[i].bounds;
        total = cyskalyr::merged(total, b);
        const cyskalyr::DVec3 c = (b.lower + b.upper) * 0.5;
        if (i == 0) {
            centres.lower = c;
            centres.upper = c;
        } else {
            centres.lower = cyskalyr::DVec3{(std::min)(centres.lower.x, c.x), (std::min)(centres.lower.y, c.y), (std::min)(centres.lower.z, c.z)};
            centres.upper = cyskalyr::DVec3{(std::max)(centres.upper.x, c.x), (std::max)(centres.upper.y, c.y), (std::max)(centres.upper.z, c.z)};
        }
    }

    size_t split = count / 2;
    // A leaf as large as half the node goes to one side alone, next to the root, instead of widening
    // whichever subtree its centre falls in (a terrain among small props). Equal areas: lowest proxy id.
    bool isolated = false;
    if (count > 2 && depth < 64) {
        const double area = total.surfaceArea();
        size_t largest = 0;
        for (size_t i = 1; i < count; ++i) {
            const BuildLeaf& l = leaves[i];
            const BuildLeaf& best = leaves[largest];
            if (l.area > best.area || (l.area == best.area && l.leaf < best.leaf)) {
                largest = i;
            }
        }
        if (leaves[largest].area >= 0.5 * area) {
            std::swap(leaves[0], leaves[largest]);
            split = 1;
            isolated = true;
        }
    }
    if (!isolated) {
        const cyskalyr::DVec3 ext = centres.upper - centres.lower;
        const int axis = (ext.x >= ext.y && ext.x >= ext.z) ? 0 : (ext.y >= ext.z ? 1 : 2);
        // Total order (centre, then proxy id): the same split whatever order the leaves come in.
        const auto split3 = [&](auto key) {
            std::nth_element(leaves, leaves + split, leaves + count, [&](const BuildLeaf& a, const BuildLeaf& b) {
                const double ka = key(a.bounds);
                const double kb = key(b.bounds);
                if (ka != kb) return ka < kb;
                return a.leaf < b.leaf;
            });
        };
        if (axis == 0) {
            split3([](const cyskalyr::DAabb& b) noexcept { return b.lower.x + b.upper.x; });
        } else if (axis == 1) {
            split3([](const cyskalyr::DAabb& b) noexcept { return b.lower.y + b.upper.y; });
        } else {
            split3([](const cyskalyr::DAabb& b) noexcept { return b.lower.z + b.upper.z; });
        }
    }

    const int32_t left = buildRange(leaves, split, depth + 1);
    const int32_t right = buildRange(leaves + split, count - split, depth + 1);
    const int32_t parent = allocateNode();
    Node& p = nodes_[static_cast<size_t>(parent)];
    p.left = left;
    p.right = right;
    p.bounds = cyskalyr::merged(nodes_[static_cast<size_t>(left)].bounds, nodes_[static_cast<size_t>(right)].bounds);
    p.height = 1 + (std::max)(nodes_[static_cast<size_t>(left)].height, nodes_[static_cast<size_t>(right)].height);
    nodes_[static_cast<size_t>(left)].parent = parent;
    nodes_[static_cast<size_t>(right)].parent = parent;
    return parent;
}

void MultiLayerBroadPhase::insert(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds) {
    if (!id.valid()) {
        return;
    }
    if (id.index >= proxies_.size()) {
        proxies_.resize((std::max)(static_cast<size_t>(id.index) + 1, proxies_.size() * 2));
    } else if (proxies_[id.index].generation != 0 && proxies_[id.index].generation != id.generation) {
        // The slot still holds the proxy of the body it had before: it leaves with its slot.
        remove(layer, BodyId{id.index, proxies_[id.index].generation});
    }
    remove(layer, id);
    insertFat(layer, id, cyskalyr::inflated(bounds, Dbvt::kFatMargin));
}

void MultiLayerBroadPhase::insertFat(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& fatBounds) {
    const int32_t proxy = trees_[static_cast<size_t>(layer)].insertFat(id, fatBounds);
    ++changesSinceRebuild_[static_cast<size_t>(layer)];
    if (layer == BroadPhaseLayer::Dynamic || layer == BroadPhaseLayer::Static) {
        markPairsDirty(id);
    }
    ProxyEntry entry{};
    entry.layer = layer;
    entry.proxyId = proxy;
    if (layer == BroadPhaseLayer::Dynamic) {
        entry.dynamicIndex = static_cast<uint32_t>(dynamicProxies_.size());
        dynamicProxies_.push_back(DynamicProxy{id, proxy, true});
    }
    proxies_[id.index] = ProxySlot{entry, id.generation};
}

void MultiLayerBroadPhase::setActive(BodyId id, bool active) noexcept {
    ProxyEntry* const it = findProxy(id);
    if (it == nullptr || it->layer != BroadPhaseLayer::Dynamic || it->active == active) {
        return;
    }
    it->active = active;
    trees_[static_cast<size_t>(BroadPhaseLayer::Dynamic)].setLeafActive(it->proxyId, active);
    markPairsDirty(id);
    if (it->dynamicIndex < dynamicProxies_.size()) {
        dynamicProxies_[it->dynamicIndex].active = active;
    }
    if (active) {
        --inactiveDynamicCount_;
    } else {
        ++inactiveDynamicCount_;
    }
}

void MultiLayerBroadPhase::update(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds, const cyskalyr::DVec3& displacement,
                                  bool enlargeOnly) {
    ProxyEntry* const it = findProxy(id);
    if (it == nullptr) {
        insert(layer, id, bounds);
        return;
    }
    if (it->layer != layer) {
        remove(it->layer, id);
        insert(layer, id, bounds);
        return;
    }
    Dbvt& tree = trees_[static_cast<size_t>(layer)];
    const bool reinserted = (enlargeOnly && layer == BroadPhaseLayer::Dynamic)
        ? tree.enlarge(it->proxyId, bounds, displacement)
        : tree.update(it->proxyId, bounds, displacement);
    if (reinserted && (layer == BroadPhaseLayer::Dynamic || layer == BroadPhaseLayer::Static)) {
        markPairsDirty(id);
    }
}

bool MultiLayerBroadPhase::needsUpdate(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds) const noexcept {
    const ProxyEntry* const it = findProxy(id);
    if (it == nullptr || it->layer != layer) {
        return true;
    }
    return !trees_[static_cast<size_t>(layer)].fits(it->proxyId, bounds);
}

void MultiLayerBroadPhase::remove(BroadPhaseLayer, BodyId id) {
    ProxyEntry* const it = findProxy(id);
    if (it == nullptr) {
        return;
    }
    const BroadPhaseLayer actualLayer = it->layer;
    const uint32_t dynIdx = it->dynamicIndex;
    if (actualLayer == BroadPhaseLayer::Dynamic && !it->active && inactiveDynamicCount_ > 0) {
        --inactiveDynamicCount_;
    }
    trees_[static_cast<size_t>(actualLayer)].remove(it->proxyId);
    ++changesSinceRebuild_[static_cast<size_t>(actualLayer)];
    if (actualLayer == BroadPhaseLayer::Dynamic || actualLayer == BroadPhaseLayer::Static) {
        markPairsDirty(id);
    }
    proxies_[id.index] = ProxySlot{};
    if (actualLayer == BroadPhaseLayer::Dynamic && dynIdx < dynamicProxies_.size()) {
        // O(1) swap-remove; the moved body's index is patched in its proxy entry.
        const DynamicProxy moved = dynamicProxies_.back();
        dynamicProxies_[dynIdx] = moved;
        dynamicProxies_.pop_back();
        if (moved.id != id) {
            ProxyEntry* const mit = findProxy(moved.id);
            if (mit != nullptr) {
                mit->dynamicIndex = dynIdx;
            }
        }
    }
}

void MultiLayerBroadPhase::clear() {
    for (auto& tree : trees_) {
        tree = Dbvt{};
    }
    changesSinceRebuild_.fill(0);
    proxies_.clear();
    dynamicProxies_.clear();
    inactiveDynamicCount_ = 0;
    pairs_.clear();
    pairCache_.clear();
    std::fill(pairDirty_.begin(), pairDirty_.end(), uint8_t{0});
    pairDirtyList_.clear();
    trackPairs_ = false;
}

void MultiLayerBroadPhase::saveState(StateWriter& out) const {
    size_t slots = proxies_.size();
    while (slots != 0 && proxies_[slots - 1].generation == 0) --slots;
    out(static_cast<uint32_t>(slots));
    out.column<uint32_t>(slots, [this](size_t i) { return proxies_[i].generation; });
    out.column<BroadPhaseLayer>(slots, [this](size_t i) { return proxies_[i].entry.layer; });
    out.column<uint8_t>(slots, [this](size_t i) { return static_cast<uint8_t>(proxies_[i].entry.active ? 1 : 0); });
    uint32_t count = 0;
    for (size_t i = 0; i < slots; ++i) {
        count += proxies_[i].generation != 0 ? 1u : 0u;
    }
    out(count);
    size_t slot = 0;
    out.column<cyskalyr::DAabb>(count, [this, &slot](size_t) {
        while (proxies_[slot].generation == 0) ++slot;
        const ProxyEntry& proxy = proxies_[slot++].entry;
        return trees_[static_cast<size_t>(proxy.layer)].fatBounds(proxy.proxyId);
    });
    out.list(pairs_);
    out.array(pairCache_.data(), pairs_.size());
    out.list(pairDirtyList_);
    out(trackPairs_);
}

bool MultiLayerBroadPhase::readState(StateReader& in, uint32_t slotCount, bool apply) {
    uint32_t slots = 0;
    in(slots);
    const auto generations = in.array<uint32_t>(slots);
    const auto layers = in.array<BroadPhaseLayer>(slots);
    const auto active = in.array<uint8_t>(slots);
    const auto bounds = in.list<cyskalyr::DAabb>();
    const auto pairs = in.list<BroadPhasePair>();
    const auto cache = in.array<uint32_t>(pairs.count);
    const auto dirty = in.list<uint32_t>();
    bool track = false;
    in(track);
    if (!in.ok()) return false;

    if (!apply) {
        bool good = slots <= slotCount;
        size_t count = 0;
        for (size_t i = 0; good && i < slots; ++i) {
            count += generations[i] != 0 ? 1u : 0u;
            good = static_cast<size_t>(layers[i]) < static_cast<size_t>(BroadPhaseLayer::Count) && active[i] <= 1;
        }
        good = good && count == bounds.count;
        for (size_t i = 0; good && i < bounds.count; ++i) {
            const cyskalyr::DAabb box = bounds[i];
            good = cyskalyr::isFinite(box.lower) && cyskalyr::isFinite(box.upper) && box.lower.x <= box.upper.x
                && box.lower.y <= box.upper.y && box.lower.z <= box.upper.z;
        }
        for (size_t i = 0; good && i < pairs.count; ++i) {
            const BroadPhasePair pair = pairs[i];
            good = pair.a < pair.b && pair.a.index < slotCount && pair.b.index < slotCount && (i == 0 || pairs[i - 1] < pair);
        }
        for (size_t i = 0; good && i < dirty.count; ++i) {
            good = dirty[i] < slotCount;
        }
        if (!good) in.fail();
        return in.ok();
    }

    // Until the end, no pair is marked: those of the state come with what changed since they were found.
    trackPairs_ = false;
    for (const uint32_t slot : pairDirtyList_) {
        pairDirty_[slot] = 0;
    }
    pairDirtyList_.clear();

    for (uint32_t i = 0; i < proxies_.size(); ++i) {
        const ProxySlot proxy = proxies_[i];
        if (proxy.generation != 0 && (i >= slots || proxy.generation != generations[i] || proxy.entry.layer != layers[i])) {
            remove(proxy.entry.layer, BodyId{i, proxy.generation});
        }
    }
    if (proxies_.size() < slots) {
        proxies_.resize(slots);
    }
    const auto sameBounds = [this](const ProxyEntry& proxy, const cyskalyr::DAabb& box) noexcept {
        const cyskalyr::DAabb mine = trees_[static_cast<size_t>(proxy.layer)].fatBounds(proxy.proxyId);
        return std::memcmp(&mine, &box, sizeof(box)) == 0;
    };
    // As at the end of a step: when many leaves of the dynamic tree change, it is rebuilt rather than updated one by one.
    size_t changing = 0;
    for (uint32_t i = 0, k = 0; i < slots; ++i) {
        if (generations[i] == 0) continue;
        const cyskalyr::DAabb box = bounds[k++];
        const ProxySlot& proxy = proxies_[i];
        changing += layers[i] == BroadPhaseLayer::Dynamic && proxy.generation != 0 && !sameBounds(proxy.entry, box) ? 1u : 0u;
    }
    const bool rebuild = changing != 0 && dynamicRebuildDue(changing);
    for (uint32_t i = 0, k = 0; i < slots; ++i) {
        if (generations[i] == 0) continue;
        const BodyId id{i, generations[i]};
        const cyskalyr::DAabb box = bounds[k++];
        const ProxySlot& proxy = proxies_[i];
        if (proxy.generation == 0) {
            insertFat(layers[i], id, box);
        } else if (!sameBounds(proxy.entry, box)) {
            const bool dynamic = layers[i] == BroadPhaseLayer::Dynamic;
            trees_[static_cast<size_t>(layers[i])].setFatBounds(proxy.entry.proxyId, box, rebuild && dynamic);
            if (!dynamic) ++changesSinceRebuild_[static_cast<size_t>(layers[i])];
        }
        setActive(id, active[i] != 0);
    }
    if (rebuild) {
        rebuildDynamicTree();
    }

    pairs_.resize(pairs.count);
    pairs.copyTo(pairs_.data());
    pairCache_.resize(cache.count);
    cache.copyTo(pairCache_.data());
    trackPairs_ = true;
    for (size_t i = 0; i < dirty.count; ++i) {
        markPairsDirty(BodyId{dirty[i], 1u});
    }
    trackPairs_ = track;
    return in.ok();
}

void MultiLayerBroadPhase::markPairsDirty(BodyId id) {
    if (!trackPairs_ || id.index == kInvalidIndex) {
        return;
    }
    if (pairDirty_.size() <= id.index) {
        pairDirty_.resize((std::max)(static_cast<size_t>(id.index) + 1, pairDirty_.size() * 2), uint8_t{0});
    }
    if (pairDirty_[id.index] == 0) {
        pairDirty_[id.index] = 1;
        pairDirtyList_.push_back(id.index);
    }
}

bool MultiLayerBroadPhase::optimize(bool force) {
    bool rebuilt = false;
    for (size_t i = 0; i < static_cast<size_t>(BroadPhaseLayer::Count); ++i) {
        if (i == static_cast<size_t>(BroadPhaseLayer::Dynamic)) continue;
        const size_t changes = changesSinceRebuild_[i];
        if (changes == 0) continue;
        if (!force && changes * 8 < trees_[i].leafCount()) continue;
        CYI_SCOPE("Cyphys/BroadPhase/rebuild");
        trees_[i].rebuild();
        changesSinceRebuild_[i] = 0;
        rebuilt = true;
    }
    return rebuilt;
}

bool MultiLayerBroadPhase::dynamicRebuildDue(size_t pendingUpdates, size_t leavesPerChange) const noexcept {
    const Dbvt& tree = trees_[static_cast<size_t>(BroadPhaseLayer::Dynamic)];
    const size_t changes = tree.reinsertionsSinceRebuild() + changesSinceRebuild_[static_cast<size_t>(BroadPhaseLayer::Dynamic)]
        + pendingUpdates;
    return changes != 0 && changes * leavesPerChange >= tree.leafCount();
}

void MultiLayerBroadPhase::rebuildDynamicTree() {
    Dbvt& tree = trees_[static_cast<size_t>(BroadPhaseLayer::Dynamic)];
    // One leaf in eight reinserted, inserted or removed: a world of sleeping bodies with a few moving ones
    // is rebuilt now and then, a pile in motion every step (its leaves are all reinserted each step).
    if (!dynamicRebuildDue(0)) {
        return;
    }
    CYI_SCOPE("Cyphys/BroadPhase/rebuildDynamic");
    tree.rebuild();
    changesSinceRebuild_[static_cast<size_t>(BroadPhaseLayer::Dynamic)] = 0;
}

void MultiLayerBroadPhase::queryAabb(
    BroadPhaseLayerMask layerMask,
    const cyskalyr::DAabb& box,
    FunctionRef<void(BodyId)> callback) const {
    for (size_t i = 0; i < static_cast<size_t>(BroadPhaseLayer::Count); ++i) {
        if ((layerMask & static_cast<BroadPhaseLayerMask>(1u << i)) != 0) {
            trees_[i].queryAabb(box, callback);
        }
    }
}

void MultiLayerBroadPhase::queryRay(
    BroadPhaseLayerMask layerMask,
    const cyskalyr::DVec3& origin,
    const cyskalyr::DVec3& dir,
    double maxT,
    FunctionRef<void(BodyId, double tMin)> callback) const {
    for (size_t i = 0; i < static_cast<size_t>(BroadPhaseLayer::Count); ++i) {
        if ((layerMask & static_cast<BroadPhaseLayerMask>(1u << i)) != 0) {
            trees_[i].queryRay(origin, dir, maxT, callback);
        }
    }
}

void MultiLayerBroadPhase::queryRayClosest(
    BroadPhaseLayerMask layerMask,
    const cyskalyr::DVec3& origin,
    const cyskalyr::DVec3& dir,
    double maxT,
    FunctionRef<double(BodyId, double tMin)> callback) const {
    double best = maxT;
    for (size_t i = 0; i < static_cast<size_t>(BroadPhaseLayer::Count); ++i) {
        if ((layerMask & static_cast<BroadPhaseLayerMask>(1u << i)) != 0) {
            trees_[i].queryRayClosest(origin, dir, best, [&](BodyId id, double tMin) {
                best = (std::min)(best, callback(id, tMin));
                return best;
            });
        }
    }
}

void MultiLayerBroadPhase::queryBoxCastClosest(
    BroadPhaseLayerMask layerMask,
    const cyskalyr::DAabb& box,
    const cyskalyr::DVec3& displacement,
    double maxFraction,
    FunctionRef<double(BodyId, double tMin)> callback) const {
    double best = maxFraction;
    for (size_t i = 0; i < static_cast<size_t>(BroadPhaseLayer::Count); ++i) {
        if ((layerMask & static_cast<BroadPhaseLayerMask>(1u << i)) != 0) {
            trees_[i].queryBoxCastClosest(box, displacement, best, [&](BodyId id, double tMin) {
                best = (std::min)(best, callback(id, tMin));
                return best;
            });
        }
    }
}

namespace {

/// Dynamic proxies per pair search chunk: fixed, so chunk contents never depend on the worker count.
constexpr size_t kPairChunk = 64;

} // namespace

void MultiLayerBroadPhase::collectPairsOfRange(size_t begin, size_t end, std::vector<BroadPhasePair>& out) const {
    const Dbvt& dynTree = trees_[static_cast<size_t>(BroadPhaseLayer::Dynamic)];
    const Dbvt& statTree = trees_[static_cast<size_t>(BroadPhaseLayer::Static)];
    const bool anyInactive = inactiveDynamicCount_ > 0;
    for (size_t k = begin; k < end; ++k) {
        const DynamicProxy& dp = dynamicProxies_[k];
        // Sleeping proxies never initiate queries: their pairs with awake bodies are reported by the awake
        // side, sleeping-vs-sleeping and sleeping-vs-static pairs are skipped entirely.
        if (!dp.active) {
            continue;
        }
        const BodyId dynId = dp.id;
        const cyskalyr::DAabb box = dynTree.fatBounds(dp.proxyId);

        // Dynamic vs Dynamic (avoid duplicates using strict ordering; a smaller-id partner that sleeps
        // does not query, so the awake side reports that pair)
        dynTree.queryAabbProxies(box, [&](int32_t proxy) {
            const BodyId other = dynTree.bodyId(proxy);
            if (dynId < other) {
                out.push_back(BroadPhasePair{dynId, other});
            } else if (anyInactive && other < dynId && !dynTree.leafActive(proxy)) {
                out.push_back(BroadPhasePair{other, dynId});
            }
        });

        // Dynamic vs Static (always normalize order to (min, max))
        statTree.queryAabb(box, [&](BodyId statId) {
            const BodyId a = (dynId < statId) ? dynId : statId;
            const BodyId b = (dynId < statId) ? statId : dynId;
            out.push_back(BroadPhasePair{a, b});
        });
    }
    std::sort(out.begin(), out.end());
}

void MultiLayerBroadPhase::computeOverlappingPairs(std::vector<BroadPhasePair>& outPairs, IJobSystem* jobs) {
    CYI_SCOPE("Cyphys/World/broadPhase");
    // Past a quarter of the dynamic proxies, querying everything in parallel chunks is cheaper.
    if (!trackPairs_ || pairDirtyList_.size() * 4 > dynamicProxies_.size()) {
        computeAllPairs(jobs);
    } else if (!pairDirtyList_.empty()) {
        updateChangedPairs();
    }
    for (const uint32_t slot : pairDirtyList_) {
        pairDirty_[slot] = 0;
    }
    pairDirtyList_.clear();
    trackPairs_ = true;
    outPairs.assign(pairs_.begin(), pairs_.end());
}

void MultiLayerBroadPhase::updateChangedPairs() {
    CYI_SCOPE("Cyphys/BroadPhase/changedPairs");
    const Dbvt& dynTree = trees_[static_cast<size_t>(BroadPhaseLayer::Dynamic)];
    const Dbvt& statTree = trees_[static_cast<size_t>(BroadPhaseLayer::Static)];
    auto dirty = [this](BodyId id) noexcept {
        return id.index < pairDirty_.size() && pairDirty_[id.index] != 0;
    };

    // 1. The pairs of the changed proxies, by the rules of the full search: dynamic-dynamic pairs with an active
    //    side, active dynamic against static.
    freshPairs_.clear();
    auto push = [this](BodyId x, BodyId y) {
        freshPairs_.push_back(x < y ? BroadPhasePair{x, y} : BroadPhasePair{y, x});
    };
    for (const uint32_t slot : pairDirtyList_) {
        // The body that holds the slot now, which may not be the one it was marked for.
        const BodyId id{slot, slot < proxies_.size() ? proxies_[slot].generation : 0u};
        const ProxyEntry* const it = findProxy(id);
        if (it == nullptr) continue; // removed: its pairs are dropped below
        const ProxyEntry& e = *it;
        if (e.layer == BroadPhaseLayer::Dynamic) {
            const cyskalyr::DAabb box = dynTree.fatBounds(e.proxyId);
            const bool active = e.active;
            dynTree.queryAabbProxies(box, [&](int32_t proxy) {
                if (proxy == e.proxyId) return;
                if (!active && !dynTree.leafActive(proxy)) return;
                push(id, dynTree.bodyId(proxy));
            });
            if (active) {
                statTree.queryAabb(box, [&](BodyId statId) { push(id, statId); });
            }
        } else if (e.layer == BroadPhaseLayer::Static) {
            const cyskalyr::DAabb box = statTree.fatBounds(e.proxyId);
            dynTree.queryAabbProxies(box, [&](int32_t proxy) {
                if (dynTree.leafActive(proxy)) push(id, dynTree.bodyId(proxy));
            });
        }
    }
    // Two changed proxies find their pair twice.
    std::sort(freshPairs_.begin(), freshPairs_.end());
    freshPairs_.erase(std::unique(freshPairs_.begin(), freshPairs_.end()), freshPairs_.end());

    // 2. Unchanged pairs (neither side changed, so their overlap and activity did not either) keep their cache
    //    byte; both lists are sorted and disjoint (every fresh pair has a changed side): merge them.
    const size_t total = pairs_.size() + freshPairs_.size();
    if (mergeScratch_.size() < total) {
        mergeScratch_.resize(total);
    }
    if (cacheScratch_.size() < total) {
        cacheScratch_.resize(total);
    }
    size_t out = 0;
    size_t f = 0;
    for (size_t i = 0; i < pairs_.size(); ++i) {
        const BroadPhasePair& p = pairs_[i];
        if (dirty(p.a) || dirty(p.b)) continue;
        while (f < freshPairs_.size() && freshPairs_[f] < p) {
            mergeScratch_[out] = freshPairs_[f++];
            cacheScratch_[out++] = 0;
        }
        mergeScratch_[out] = p;
        cacheScratch_[out++] = pairCache_[i];
    }
    while (f < freshPairs_.size()) {
        mergeScratch_[out] = freshPairs_[f++];
        cacheScratch_[out++] = 0;
    }
    pairs_.resize(out);
    pairCache_.resize(out);
    std::copy(mergeScratch_.begin(), mergeScratch_.begin() + static_cast<std::ptrdiff_t>(out), pairs_.begin());
    std::copy(cacheScratch_.begin(), cacheScratch_.begin() + static_cast<std::ptrdiff_t>(out), pairCache_.begin());
}

void MultiLayerBroadPhase::computeAllPairs(IJobSystem* jobs) {
    // The cache bytes of the pairs that survive are carried over by a merge-join with the old list.
    oldPairs_.swap(pairs_);
    oldCache_.swap(pairCache_);
    computeAllPairsInto(pairs_, jobs);
    pairCache_.assign(pairs_.size(), uint32_t{0});
    size_t o = 0;
    for (size_t i = 0; i < pairs_.size() && o < oldPairs_.size(); ++i) {
        while (o < oldPairs_.size() && oldPairs_[o] < pairs_[i]) ++o;
        if (o < oldPairs_.size() && oldPairs_[o] == pairs_[i]) pairCache_[i] = oldCache_[o];
    }
}

void MultiLayerBroadPhase::computeAllPairsInto(std::vector<BroadPhasePair>& outPairs, IJobSystem* jobs) {
    outPairs.clear();
    const size_t proxyCount = dynamicProxies_.size();
    const size_t chunkCount = (proxyCount + kPairChunk - 1) / kPairChunk;
    if (chunkCount == 0) {
        return;
    }
    if (chunkPairs_.size() < chunkCount) {
        chunkPairs_.resize(chunkCount);
    }

    // 1. Queries, one sorted pair list per fixed chunk of dynamic proxies.
    auto queryChunks = [this, proxyCount](size_t first, size_t last, size_t) {
        CYI_SCOPE("Cyphys/BroadPhase/query");
        for (size_t c = first; c < last; ++c) {
            std::vector<BroadPhasePair>& out = chunkPairs_[c];
            out.clear();
            collectPairsOfRange(c * kPairChunk, (std::min)(proxyCount, (c + 1) * kPairChunk), out);
        }
    };
    const bool parallel = jobs != nullptr && jobs->workerCount() > 1 && chunkCount > 1;
    if (parallel) {
        jobs->parallelFor(chunkCount, 1, queryChunks);
    } else {
        queryChunks(0, chunkCount, 0);
    }

    // 2. Concatenate in chunk order: runBounds_ holds the start of every sorted run.
    runBounds_.resize(chunkCount + 1);
    size_t total = 0;
    for (size_t c = 0; c < chunkCount; ++c) {
        runBounds_[c] = total;
        total += chunkPairs_[c].size();
    }
    runBounds_[chunkCount] = total;
    outPairs.resize(total);
    auto copyChunks = [this, &outPairs](size_t first, size_t last, size_t) {
        for (size_t c = first; c < last; ++c) {
            std::copy(chunkPairs_[c].begin(), chunkPairs_[c].end(), outPairs.begin() + static_cast<std::ptrdiff_t>(runBounds_[c]));
        }
    };
    if (parallel) {
        jobs->parallelFor(chunkCount, 4, copyChunks);
    } else {
        copyChunks(0, chunkCount, 0);
    }

    // 3. Merge adjacent runs pairwise until one is left (each pass merges disjoint ranges in parallel).
    //    Merging sorted runs gives the one sorted sequence: the same as one std::sort of every pair.
    CYI_SCOPE("Cyphys/BroadPhase/merge");
    if (mergeScratch_.size() < total) {
        mergeScratch_.resize(total);
    }
    std::vector<BroadPhasePair>* src = &outPairs;
    std::vector<BroadPhasePair>* dst = &mergeScratch_;
    size_t runs = chunkCount;
    while (runs > 1) {
        const size_t merges = (runs + 1) / 2;
        auto mergePass = [&](size_t first, size_t last, size_t) {
            for (size_t m = first; m < last; ++m) {
                const size_t r0 = 2 * m;
                const size_t lo = runBounds_[r0];
                const size_t mid = runBounds_[(std::min)(r0 + 1, runs)];
                const size_t hi = runBounds_[(std::min)(r0 + 2, runs)];
                std::merge(src->begin() + static_cast<std::ptrdiff_t>(lo), src->begin() + static_cast<std::ptrdiff_t>(mid),
                           src->begin() + static_cast<std::ptrdiff_t>(mid), src->begin() + static_cast<std::ptrdiff_t>(hi),
                           dst->begin() + static_cast<std::ptrdiff_t>(lo));
            }
        };
        if (parallel && merges > 1) {
            jobs->parallelFor(merges, 1, mergePass);
        } else {
            mergePass(0, merges, 0);
        }
        // The bounds of the merged runs: every other bound.
        for (size_t m = 0; m < merges; ++m) {
            runBounds_[m] = runBounds_[2 * m];
        }
        runBounds_[merges] = total;
        runs = merges;
        std::swap(src, dst);
    }
    if (src != &outPairs) {
        std::copy(src->begin(), src->begin() + static_cast<std::ptrdiff_t>(total), outPairs.begin());
    }
    outPairs.erase(std::unique(outPairs.begin(), outPairs.end()), outPairs.end());
}

} // namespace cyphys
