#include "cyphys/collision/TriangleMeshShape.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace cyphys {

namespace {

inline void computeSafeInvDir(const Vec3& dir, float outInvDir[3]) noexcept {
    constexpr float kLarge = 1e30f;
    outInvDir[0] = (math::abs(dir.x) > 1e-30f) ? (1.0f / dir.x) : (dir.x < 0.0f ? -kLarge : kLarge);
    outInvDir[1] = (math::abs(dir.y) > 1e-30f) ? (1.0f / dir.y) : (dir.y < 0.0f ? -kLarge : kLarge);
    outInvDir[2] = (math::abs(dir.z) > 1e-30f) ? (1.0f / dir.z) : (dir.z < 0.0f ? -kLarge : kLarge);
}

} // namespace

TriangleMeshShape::TriangleMeshShape(
    std::vector<Vec3> vertices,
    std::vector<MeshTriangle> triangles,
    std::vector<Vec2> uvs,
    std::vector<Bvh8Node> bvh8Nodes,
    std::vector<Bvh4Node> bvh4Nodes,
    Aabb3f bounds) noexcept
    : vertices_(std::move(vertices)),
      triangles_(std::move(triangles)),
      uvs_(std::move(uvs)),
      bvh8Nodes_(std::move(bvh8Nodes)),
      bvh4Nodes_(std::move(bvh4Nodes)),
      bounds_(bounds) {
    flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
}

MassProperties TriangleMeshShape::computeMassProperties(float density) const noexcept {
    const Vec3 e = bounds_.extents();
    const float vol = math::max(8.0f * e.x * e.y * e.z, math::kEpsilon);
    const float mass = math::max(vol * density, math::kEpsilon);
    return MassProperties{mass, vol, bounds_.center(), InertiaTensor::box(mass, e)};
}

bool TriangleMeshShape::intersectTriangleRay(
    uint32_t triIndex,
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    const LocalAlphaTestFn& alphaTest) const {
    const MeshTriangle& tri = triangles_[triIndex];
    const Vec3& v0 = vertices_[tri.i0];
    const Vec3& v1 = vertices_[tri.i1];
    const Vec3& v2 = vertices_[tri.i2];

    const Vec3 e1 = v1 - v0;
    const Vec3 e2 = v2 - v0;
    const Vec3 pvec = dir.cross(e2);
    const float det = e1.dot(pvec);
    if (math::abs(det) <= 1e-10f) {
        return false;
    }
    const float invDet = 1.0f / det;
    const Vec3 tvec = origin - v0;
    const float u = tvec.dot(pvec) * invDet;
    if (u < -1e-6f || u > 1.0f + 1e-6f) {
        return false;
    }
    const Vec3 qvec = tvec.cross(e1);
    const float v = dir.dot(qvec) * invDet;
    if (v < -1e-6f || u + v > 1.0f + 1e-6f) {
        return false;
    }
    const float t = e2.dot(qvec) * invDet;
    if (t < 0.0f || t > maxT) {
        return false;
    }

    float uvU = u;
    float uvV = v;
    if (uvs_.size() == vertices_.size()) {
        const float w = 1.0f - u - v;
        const Vec2& uv0 = uvs_[tri.i0];
        const Vec2& uv1 = uvs_[tri.i1];
        const Vec2& uv2 = uvs_[tri.i2];
        uvU = w * uv0.u + u * uv1.u + v * uv2.u;
        uvV = w * uv0.v + u * uv1.v + v * uv2.v;
    }

    const bool shouldAlphaTest = alphaTest
        && (tri.surfaceFlags == 0u || (tri.surfaceFlags & TriangleSurfaceFlag_AlphaTested) != 0u);
    if (shouldAlphaTest && !alphaTest(triIndex, tri.materialSlotId, uvU, uvV)) {
        return false;
    }

    Vec3 n = e1.cross(e2).normalized(Vec3::unitY());
    if (n.dot(dir) > 0.0f) {
        n = -n;
    }
    outHit.t = t;
    outHit.normal = n;
    outHit.subIndex = triIndex;
    outHit.materialSlotId = tri.materialSlotId;
    outHit.uvU = uvU;
    outHit.uvV = uvV;
    return true;
}

bool TriangleMeshShape::raycastBruteForceLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    const LocalAlphaTestFn& alphaTest) const {
    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};

    for (uint32_t i = 0; i < static_cast<uint32_t>(triangles_.size()); ++i) {
        LocalRayHit cand{};
        if (intersectTriangleRay(i, origin, dir, bestT, cand, alphaTest)) {
            if (!hit || cand.t < bestT || (cand.t == bestT && i < best.subIndex)) {
                bestT = cand.t;
                best = cand;
                hit = true;
            }
        }
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

bool TriangleMeshShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend simdBackend,
    const LocalAlphaTestFn& alphaTest) const {
    if (triangles_.empty()) {
        return false;
    }
    if (bvh8Nodes_.empty()) {
        return raycastBruteForceLocal(origin, dir, maxT, outHit, alphaTest);
    }

    const float rayO[3] = {origin.x, origin.y, origin.z};
    float rayInvD[3];
    computeSafeInvDir(dir, rayInvD);

    struct StackItem {
        uint32_t nodeIdx;
        float tMin;
    };
    StackItem stack[128];
    int sp = 0;
    stack[sp++] = StackItem{0u, 0.0f};

    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};

    while (sp > 0) {
        const StackItem cur = stack[--sp];
        if (cur.tMin > bestT) {
            continue;
        }
        const Bvh8Node& node = bvh8Nodes_[cur.nodeIdx];

        alignas(32) float childT[8] = {};
        uint32_t mask = simd::intersectRayAabb8(
            rayO, rayInvD, bestT,
            node.minX, node.minY, node.minZ,
            node.maxX, node.maxY, node.maxZ,
            childT, simdBackend);
        const uint32_t validMask = (node.childCount >= 8u) ? 0xFFu : ((1u << node.childCount) - 1u);
        mask &= validMask;

        // Collect hits & sort far-to-near so nearest is popped first from stack.
        struct HitChild {
            uint32_t ref;
            float t;
        };
        HitChild hits[8];
        int hitCount = 0;
        for (uint32_t c = 0; c < node.childCount; ++c) {
            if ((mask & (1u << c)) != 0) {
                hits[hitCount++] = HitChild{node.childRef[c], childT[c]};
            }
        }

        // Insertion sort descending by t (closest at end => popped first).
        for (int i = 1; i < hitCount; ++i) {
            const HitChild key = hits[i];
            int j = i - 1;
            while (j >= 0 && hits[j].t < key.t) {
                hits[j + 1] = hits[j];
                --j;
            }
            hits[j + 1] = key;
        }

        for (int i = 0; i < hitCount; ++i) {
            if (hits[i].t > bestT) {
                continue;
            }
            const uint32_t ref = hits[i].ref;
            if (Bvh8Node::isLeaf(ref)) {
                const uint32_t first = Bvh8Node::leafFirst(ref);
                const uint32_t count = Bvh8Node::leafCount(ref);
                for (uint32_t k = 0; k < count; ++k) {
                    const uint32_t triIdx = first + k;
                    LocalRayHit cand{};
                    if (intersectTriangleRay(triIdx, origin, dir, bestT, cand, alphaTest)) {
                        if (!hit || cand.t < bestT || (cand.t == bestT && triIdx < best.subIndex)) {
                            bestT = cand.t;
                            best = cand;
                            hit = true;
                        }
                    }
                }
            } else if (sp < 128) {
                stack[sp++] = StackItem{ref, hits[i].t};
            }
        }
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

bool TriangleMeshShape::raycastBvh4Local(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend simdBackend,
    const LocalAlphaTestFn& alphaTest) const {
    if (triangles_.empty()) {
        return false;
    }
    if (bvh4Nodes_.empty()) {
        return raycastBruteForceLocal(origin, dir, maxT, outHit, alphaTest);
    }

    const float rayO[3] = {origin.x, origin.y, origin.z};
    float rayInvD[3];
    computeSafeInvDir(dir, rayInvD);

    struct StackItem {
        uint32_t nodeIdx;
        float tMin;
    };
    StackItem stack[128];
    int sp = 0;
    stack[sp++] = StackItem{0u, 0.0f};

    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};

    while (sp > 0) {
        const StackItem cur = stack[--sp];
        if (cur.tMin > bestT) {
            continue;
        }
        const Bvh4Node& node = bvh4Nodes_[cur.nodeIdx];

        alignas(16) float childT[4] = {};
        uint32_t mask = simd::intersectRayAabb4(
            rayO, rayInvD, bestT,
            node.minX, node.minY, node.minZ,
            node.maxX, node.maxY, node.maxZ,
            childT, simdBackend);
        const uint32_t validMask = (node.childCount >= 4u) ? 0xFu : ((1u << node.childCount) - 1u);
        mask &= validMask;

        struct HitChild {
            uint32_t ref;
            float t;
        };
        HitChild hits[4];
        int hitCount = 0;
        for (uint32_t c = 0; c < node.childCount; ++c) {
            if ((mask & (1u << c)) != 0) {
                hits[hitCount++] = HitChild{node.childRef[c], childT[c]};
            }
        }
        for (int i = 1; i < hitCount; ++i) {
            const HitChild key = hits[i];
            int j = i - 1;
            while (j >= 0 && hits[j].t < key.t) {
                hits[j + 1] = hits[j];
                --j;
            }
            hits[j + 1] = key;
        }

        for (int i = 0; i < hitCount; ++i) {
            if (hits[i].t > bestT) {
                continue;
            }
            const uint32_t ref = hits[i].ref;
            if (Bvh8Node::isLeaf(ref)) {
                const uint32_t first = Bvh8Node::leafFirst(ref);
                const uint32_t count = Bvh8Node::leafCount(ref);
                for (uint32_t k = 0; k < count; ++k) {
                    const uint32_t triIdx = first + k;
                    LocalRayHit cand{};
                    if (intersectTriangleRay(triIdx, origin, dir, bestT, cand, alphaTest)) {
                        if (!hit || cand.t < bestT || (cand.t == bestT && triIdx < best.subIndex)) {
                            bestT = cand.t;
                            best = cand;
                            hit = true;
                        }
                    }
                }
            } else if (sp < 128) {
                stack[sp++] = StackItem{ref, hits[i].t};
            }
        }
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

void TriangleMeshShape::queryAabbLocal(
    const Aabb3f& queryBox,
    const std::function<void(uint32_t triIndex)>& callback) const {
    if (triangles_.empty() || !bounds_.overlaps(queryBox)) {
        return;
    }
    if (bvh8Nodes_.empty()) {
        for (uint32_t i = 0; i < static_cast<uint32_t>(triangles_.size()); ++i) {
            callback(i);
        }
        return;
    }

    uint32_t stack[128];
    int sp = 0;
    stack[sp++] = 0u;

    while (sp > 0) {
        const Bvh8Node& node = bvh8Nodes_[stack[--sp]];
        for (uint32_t c = 0; c < node.childCount; ++c) {
            const bool overlaps =
                node.minX[c] <= queryBox.max.x && node.maxX[c] >= queryBox.min.x &&
                node.minY[c] <= queryBox.max.y && node.maxY[c] >= queryBox.min.y &&
                node.minZ[c] <= queryBox.max.z && node.maxZ[c] >= queryBox.min.z;
            if (!overlaps) {
                continue;
            }
            const uint32_t ref = node.childRef[c];
            if (Bvh8Node::isLeaf(ref)) {
                const uint32_t first = Bvh8Node::leafFirst(ref);
                const uint32_t count = Bvh8Node::leafCount(ref);
                for (uint32_t k = 0; k < count; ++k) {
                    callback(first + k);
                }
            } else if (sp < 128) {
                stack[sp++] = ref;
            }
        }
    }
}

} // namespace cyphys
