#include <CyInsightLib/Macros.hpp>
#include "cyphys/collision/BroadPhase.h"

#include <cyskalyr/geom/Intersections.h>
#include <cyskalyr/geom/Ray.h>

#include <algorithm>
#include <cmath>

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
    const int32_t leaf = allocateNode();
    Node& n = nodes_[static_cast<size_t>(leaf)];
    n.bounds = cyskalyr::inflated(bounds, fatMargin_);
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

bool Dbvt::update(int32_t proxyId, const cyskalyr::DAabb& newBounds, const cyskalyr::DVec3& displacement) {
    Node& n = nodes_[static_cast<size_t>(proxyId)];
    if (cyskalyr::contains(n.bounds, newBounds)) {
        return false;
    }
    removeLeaf(proxyId);

    cyskalyr::DAabb fat = cyskalyr::inflated(newBounds, fatMargin_);
    const cyskalyr::DVec3 pred = displacement * 2.0;
    if (pred.x < 0.0) fat.lower.x += pred.x; else fat.upper.x += pred.x;
    if (pred.y < 0.0) fat.lower.y += pred.y; else fat.upper.y += pred.y;
    if (pred.z < 0.0) fat.lower.z += pred.z; else fat.upper.z += pred.z;

    nodes_[static_cast<size_t>(proxyId)].bounds = fat;
    insertLeaf(proxyId);
    return true;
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

void MultiLayerBroadPhase::insert(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds) {
    remove(layer, id);
    const int32_t proxy = trees_[static_cast<size_t>(layer)].insert(id, bounds);
    ProxyEntry entry{};
    entry.layer = layer;
    entry.proxyId = proxy;
    if (layer == BroadPhaseLayer::Dynamic) {
        entry.dynamicIndex = static_cast<uint32_t>(dynamicBodies_.size());
        dynamicBodies_.push_back(id);
    }
    proxyMap_[id.packed()] = entry;
}

void MultiLayerBroadPhase::setActive(BodyId id, bool active) noexcept {
    const auto it = proxyMap_.find(id.packed());
    if (it == proxyMap_.end() || it->second.layer != BroadPhaseLayer::Dynamic || it->second.active == active) {
        return;
    }
    it->second.active = active;
    if (active) {
        --inactiveDynamicCount_;
    } else {
        ++inactiveDynamicCount_;
    }
}

void MultiLayerBroadPhase::update(BroadPhaseLayer layer, BodyId id, const cyskalyr::DAabb& bounds, const cyskalyr::DVec3& displacement) {
    const auto it = proxyMap_.find(id.packed());
    if (it == proxyMap_.end()) {
        insert(layer, id, bounds);
        return;
    }
    if (it->second.layer != layer) {
        remove(it->second.layer, id);
        insert(layer, id, bounds);
        return;
    }
    trees_[static_cast<size_t>(layer)].update(it->second.proxyId, bounds, displacement);
}

void MultiLayerBroadPhase::remove(BroadPhaseLayer, BodyId id) {
    const auto it = proxyMap_.find(id.packed());
    if (it == proxyMap_.end()) {
        return;
    }
    const BroadPhaseLayer actualLayer = it->second.layer;
    const uint32_t dynIdx = it->second.dynamicIndex;
    if (actualLayer == BroadPhaseLayer::Dynamic && !it->second.active && inactiveDynamicCount_ > 0) {
        --inactiveDynamicCount_;
    }
    trees_[static_cast<size_t>(actualLayer)].remove(it->second.proxyId);
    proxyMap_.erase(it);
    if (actualLayer == BroadPhaseLayer::Dynamic && dynIdx < dynamicBodies_.size()) {
        // O(1) swap-remove; the moved body's index is patched in its proxy entry.
        const BodyId moved = dynamicBodies_.back();
        dynamicBodies_[dynIdx] = moved;
        dynamicBodies_.pop_back();
        if (moved != id) {
            const auto mit = proxyMap_.find(moved.packed());
            if (mit != proxyMap_.end()) {
                mit->second.dynamicIndex = dynIdx;
            }
        }
    }
}

void MultiLayerBroadPhase::clear() {
    for (auto& tree : trees_) {
        tree = Dbvt{};
    }
    proxyMap_.clear();
    dynamicBodies_.clear();
    inactiveDynamicCount_ = 0;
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

void MultiLayerBroadPhase::computeOverlappingPairs(std::vector<BroadPhasePair>& outPairs) const {
    CYI_SCOPE("Cyphys/World/broadPhase");
    outPairs.clear();
    const Dbvt& dynTree = trees_[static_cast<size_t>(BroadPhaseLayer::Dynamic)];
    const Dbvt& statTree = trees_[static_cast<size_t>(BroadPhaseLayer::Static)];

    const bool anyInactive = inactiveDynamicCount_ > 0;
    for (BodyId dynId : dynamicBodies_) {
        const auto it = proxyMap_.find(dynId.packed());
        if (it == proxyMap_.end()) {
            continue;
        }
        // Sleeping proxies never initiate queries: their pairs with awake bodies are reported by the awake
        // side, sleeping-vs-sleeping and sleeping-vs-static pairs are skipped entirely.
        if (!it->second.active) {
            continue;
        }
        const cyskalyr::DAabb box = dynTree.fatBounds(it->second.proxyId);

        // Dynamic vs Dynamic (avoid duplicates using strict ordering; a smaller-id partner that sleeps
        // does not query, so the awake side reports that pair)
        dynTree.queryAabb(box, [&](BodyId other) {
            if (dynId < other) {
                outPairs.push_back(BroadPhasePair{dynId, other});
            } else if (anyInactive && other < dynId) {
                const auto oit = proxyMap_.find(other.packed());
                if (oit != proxyMap_.end() && !oit->second.active) {
                    outPairs.push_back(BroadPhasePair{other, dynId});
                }
            }
        });

        // Dynamic vs Static (always normalize order to (min, max))
        statTree.queryAabb(box, [&](BodyId statId) {
            const BodyId a = (dynId < statId) ? dynId : statId;
            const BodyId b = (dynId < statId) ? statId : dynId;
            outPairs.push_back(BroadPhasePair{a, b});
        });
    }

    // Deterministic canonical sort independent of insertion or thread order.
    std::sort(outPairs.begin(), outPairs.end());
    outPairs.erase(std::unique(outPairs.begin(), outPairs.end()), outPairs.end());
}

} // namespace cyphys
