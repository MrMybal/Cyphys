#include "cyphys/collision/ConvexHullShape.h"

#include <algorithm>
#include <limits>
#include <utility>
#include "math/DeterminismMath.h"

namespace cyphys {

ConvexHullShape::ConvexHullShape(
    std::vector<cyskalyr::Vec3> vertices,
    std::vector<ConvexFace> faces,
    std::vector<uint32_t> faceIndices,
    float volume,
    cyskalyr::Vec3 centerOfMass,
    InertiaTensor unitInertia)
    : vertices_(std::move(vertices)),
      faces_(std::move(faces)),
      faceIndices_(std::move(faceIndices)),
      volume_(volume),
      centerOfMass_(centerOfMass),
      unitInertia_(unitInertia) {
    flags_ = ShapeFlag_SimpleCollision;
    bounds_ = cyskalyr::Aabb::empty();
    for (const cyskalyr::Vec3& v : vertices_) {
        bounds_.expand(v);
    }
    if (bounds_.isEmpty()) {
        bounds_ = cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {1.0f, 1.0f, 1.0f});
    }
    // Keep the cooked volume as is (tiny hulls, e.g. a 4 mm cube = 6.4e-8 m^3, are legitimate). Only a
    // non-finite or non-positive volume is replaced, by a floor relative to the hull's own size.
    if (!(volume_ > 0.0f) || !cyskalyr::isFinite(volume_)) {
        const cyskalyr::Vec3 s = bounds_.size();
        volume_ = (cyskalyr::max)(1e-6f * s.x * s.y * s.z, std::numeric_limits<float>::min());
    }

    // Vertex adjacency from the face polygons (only needed for large hulls).
    const uint32_t vc = static_cast<uint32_t>(vertices_.size());
    if (vertices_.size() >= kHillClimbMinVertices) {
        std::vector<std::pair<uint32_t, uint32_t>> edges;
        bool valid = true;
        for (const ConvexFace& f : faces_) {
            if (f.indexCount < 2 || static_cast<size_t>(f.firstIndex) + f.indexCount > faceIndices_.size()) {
                valid = false;
                break;
            }
            for (uint32_t k = 0; k < f.indexCount; ++k) {
                const uint32_t a = faceIndices_[f.firstIndex + k];
                const uint32_t b = faceIndices_[f.firstIndex + (k + 1) % f.indexCount];
                if (a >= vc || b >= vc) {
                    valid = false;
                    break;
                }
                if (a != b) {
                    edges.emplace_back(a, b);
                    edges.emplace_back(b, a);
                }
            }
        }
        if (valid && !edges.empty()) {
            std::sort(edges.begin(), edges.end());
            edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
            adjacencyOffsets_.assign(static_cast<size_t>(vc) + 1, 0u);
            for (const auto& e : edges) {
                ++adjacencyOffsets_[static_cast<size_t>(e.first) + 1];
            }
            bool allConnected = true;
            for (uint32_t v = 0; v < vc; ++v) {
                if (adjacencyOffsets_[static_cast<size_t>(v) + 1] == 0u) allConnected = false;
                adjacencyOffsets_[static_cast<size_t>(v) + 1] += adjacencyOffsets_[v];
            }
            adjacency_.resize(edges.size());
            for (size_t i = 0; i < edges.size(); ++i) {
                adjacency_[i] = edges[i].second; // edges sorted by (first, second): CSR order directly
            }
            if (!allConnected) {
                // A vertex not on any face (interior point) would make hill-climbing unreliable.
                adjacencyOffsets_.clear();
                adjacency_.clear();
            }
        }
    }
}

cyskalyr::Vec3 ConvexHullShape::support(const cyskalyr::Vec3& dir) const noexcept {
    if (vertices_.empty()) {
        return cyskalyr::Vec3::zero();
    }
    auto linearScan = [&]() noexcept -> cyskalyr::Vec3 {
        float bestDot = -std::numeric_limits<float>::max();
        size_t bestIdx = 0;
        for (size_t i = 0; i < vertices_.size(); ++i) {
            const float d = cyskalyr::dot(vertices_[i], dir);
            if (d > bestDot) {
                bestDot = d;
                bestIdx = i;
            }
        }
        return vertices_[bestIdx];
    };
    if (adjacency_.empty()) {
        return linearScan();
    }

    // 1. Hill-climb from vertex 0 (deterministic start, no per-shape mutable cache => thread-safe).
    uint32_t cur = 0;
    float curDot = cyskalyr::dot(vertices_[0], dir);
    for (size_t iter = 0; iter < vertices_.size(); ++iter) {
        uint32_t bestNb = cur;
        float bestNbDot = curDot;
        for (uint32_t k = adjacencyOffsets_[cur]; k < adjacencyOffsets_[cur + 1]; ++k) {
            const uint32_t nb = adjacency_[k];
            const float d = cyskalyr::dot(vertices_[nb], dir);
            if (d > bestNbDot) {
                bestNbDot = d;
                bestNb = nb;
            }
        }
        if (bestNb == cur) break;
        cur = bestNb;
        curDot = bestNbDot;
    }

    // 2. Plateau search: explore the (connected) set of vertices within rounding tolerance of the local
    //    maximum and return the lowest index among the exact maxima, i.e. the linear-scan answer.
    const cyskalyr::Vec3 e = bounds_.extents() + cyskalyr::abs(bounds_.center());
    const float tol = 1e-5f * (cyskalyr::abs(dir.x) * e.x + cyskalyr::abs(dir.y) * e.y + cyskalyr::abs(dir.z) * e.z) + 1e-30f;
    constexpr int kMaxPlateau = 64;
    uint32_t queue[kMaxPlateau];
    int count = 0;
    int head = 0;
    queue[count++] = cur;
    uint32_t bestIdx = cur;
    float bestDot = curDot;
    while (head < count) {
        const uint32_t u = queue[head++];
        for (uint32_t k = adjacencyOffsets_[u]; k < adjacencyOffsets_[u + 1]; ++k) {
            const uint32_t nb = adjacency_[k];
            const float d = cyskalyr::dot(vertices_[nb], dir);
            if (d < curDot - tol) continue;
            bool seen = false;
            for (int q = 0; q < count; ++q) {
                if (queue[q] == nb) {
                    seen = true;
                    break;
                }
            }
            if (seen) continue;
            if (count == kMaxPlateau) {
                return linearScan(); // huge flat face facing dir: exact fallback
            }
            queue[count++] = nb;
            if (d > bestDot || (d == bestDot && nb < bestIdx)) {
                bestDot = d;
                bestIdx = nb;
            }
        }
    }
    return vertices_[bestIdx];
}

MassProperties ConvexHullShape::computeMassProperties(float density) const noexcept {
    const float mass = volume_ * density;
    if (!(mass > 0.0f) || !cyskalyr::isFinite(mass)) {
        return MassProperties{math::kEpsilon, volume_, centerOfMass_, InertiaTensor{unitInertia_.matrix * (cyskalyr::max)(density, 0.0f)}};
    }
    const cyskalyr::Mat3 scaledInertia = unitInertia_.matrix * density;
    return MassProperties{mass, volume_, centerOfMass_, InertiaTensor{scaledInertia}};
}

bool ConvexHullShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    if (faces_.empty()) {
        return false;
    }

    // Cyrus-Beck convex polyhedron clipping.
    float tEnter = 0.0f;
    float tExit = maxT;
    int enterFace = -1;

    for (size_t i = 0; i < faces_.size(); ++i) {
        const ConvexFace& f = faces_[i];
        const float num = f.distance - cyskalyr::dot(f.normal, origin);
        const float den = cyskalyr::dot(f.normal, dir);

        if (cyskalyr::abs(den) <= math::kSmallEpsilon) {
            if (num < 0.0f) {
                return false;
            }
        } else {
            const float t = num / den;
            if (den < 0.0f) {
                if (t > tEnter) {
                    tEnter = t;
                    enterFace = static_cast<int>(i);
                }
            } else {
                if (t < tExit) {
                    tExit = t;
                }
            }
            if (tEnter > tExit) {
                return false;
            }
        }
    }

    if (tEnter < 0.0f || tEnter > maxT) {
        return false;
    }

    outHit.t = tEnter;
    outHit.normal = (enterFace >= 0) ? faces_[static_cast<size_t>(enterFace)].normal : cyskalyr::normalizeOr(-dir, cyskalyr::Vec3::unitZ(), 1e-6f);
    outHit.subIndex = (enterFace >= 0) ? static_cast<uint32_t>(enterFace) : 0u;
    outHit.materialSlotId = 0;
    return true;
}

} // namespace cyphys
