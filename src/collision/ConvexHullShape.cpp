#include "cyphys/collision/ConvexHullShape.h"

#include <algorithm>
#include <limits>
#include <utility>
#include "math/PointBounds.h"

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
    bounds_ = detail::boundsOfPoints(vertices_.data(), vertices_.size());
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
    buildSatData();
}

void ConvexHullShape::buildSatData() {
    const size_t vc = vertices_.size();
    const size_t fc = faces_.size();
    if (vc < 4 || fc < 4 || vc > kSatMaxVertices || fc > kSatMaxFaces) {
        return;
    }
    for (const cyskalyr::Vec3& v : vertices_) {
        if (!cyskalyr::isFinite(v.x) || !cyskalyr::isFinite(v.y) || !cyskalyr::isFinite(v.z)) return;
    }
    const cyskalyr::Vec3 size = bounds_.size();
    // A face merged from triangles up to about 2 degrees apart keeps its vertices this close to its plane.
    const float planeTolerance = 0.05f * (size.x + size.y + size.z) + 1e-3f;

    SatData data;
    std::vector<float> offsets(fc, 0.0f);
    // Directed edges of the face polygons, with their face: a closed surface holds each one once, with its
    // reverse.
    struct DirectedEdge {
        uint32_t from;
        uint32_t to;
        uint32_t face;
    };
    std::vector<DirectedEdge> directed;
    for (size_t f = 0; f < fc; ++f) {
        const ConvexFace& face = faces_[f];
        const cyskalyr::Vec3& n = face.normal;
        const float lenSq = cyskalyr::lengthSquared(n);
        if (!(lenSq > 0.998f && lenSq < 1.002f)) return;
        if (face.indexCount < 3 || static_cast<size_t>(face.firstIndex) + face.indexCount > faceIndices_.size()) return;
        float offset = -std::numeric_limits<float>::max();
        for (const cyskalyr::Vec3& v : vertices_) {
            offset = (cyskalyr::max)(offset, cyskalyr::dot(n, v));
        }
        offsets[f] = offset;
        cyskalyr::Vec3 newell = cyskalyr::Vec3::zero();
        for (uint32_t k = 0; k < face.indexCount; ++k) {
            const uint32_t a = faceIndices_[face.firstIndex + k];
            const uint32_t b = faceIndices_[face.firstIndex + (k + 1) % face.indexCount];
            if (a >= vc || b >= vc || a == b) return;
            if (offset - cyskalyr::dot(n, vertices_[a]) > planeTolerance) return; // polygon not in the face plane
            newell += cyskalyr::cross(vertices_[a], vertices_[b]);
            directed.push_back(DirectedEdge{a, b, static_cast<uint32_t>(f)});
        }
        if (!(cyskalyr::dot(newell, n) > 0.0f)) return; // wound the other way, or degenerate
    }
    const auto before = [](const DirectedEdge& x, const DirectedEdge& y) noexcept {
        return x.from != y.from ? x.from < y.from : x.to < y.to;
    };
    std::sort(directed.begin(), directed.end(), before);
    for (size_t i = 1; i < directed.size(); ++i) {
        if (directed[i].from == directed[i - 1].from && directed[i].to == directed[i - 1].to) return;
    }
    std::vector<uint8_t> onFace(vc, 0);
    for (const DirectedEdge& e : directed) {
        const auto reverse = std::lower_bound(directed.begin(), directed.end(), DirectedEdge{e.to, e.from, 0u}, before);
        if (reverse == directed.end() || reverse->from != e.to || reverse->to != e.from) return;
        onFace[e.from] = 1;
        if (e.from < e.to) {
            data.edges.push_back(Edge{static_cast<uint16_t>(e.from), static_cast<uint16_t>(e.to),
                                      static_cast<uint16_t>(e.face), static_cast<uint16_t>(reverse->face)});
        }
    }
    for (size_t v = 0; v < vc; ++v) {
        if (onFace[v] == 0) return; // a vertex inside the hull
    }
    if (data.edges.size() > kSatMaxEdges) return;

    const size_t paddedV = (vc + 3) & ~size_t{3};
    const size_t paddedF = (fc + 3) & ~size_t{3};
    data.vertexX.resize(paddedV);
    data.vertexY.resize(paddedV);
    data.vertexZ.resize(paddedV);
    for (size_t i = 0; i < paddedV; ++i) {
        const cyskalyr::Vec3& v = vertices_[i < vc ? i : 0];
        data.vertexX[i] = v.x;
        data.vertexY[i] = v.y;
        data.vertexZ[i] = v.z;
    }
    data.planeX.resize(paddedF);
    data.planeY.resize(paddedF);
    data.planeZ.resize(paddedF);
    data.planeD.resize(paddedF);
    for (size_t i = 0; i < paddedF; ++i) {
        const size_t f = i < fc ? i : 0;
        data.planeX[i] = faces_[f].normal.x;
        data.planeY[i] = faces_[f].normal.y;
        data.planeZ[i] = faces_[f].normal.z;
        data.planeD[i] = offsets[f];
    }
    // The centre of mass, or failing that the mean of the vertices, with its distance to the nearest plane.
    cyskalyr::Vec3 mean = cyskalyr::Vec3::zero();
    for (const cyskalyr::Vec3& v : vertices_) {
        mean += v;
    }
    mean = mean * (1.0f / static_cast<float>(vc));
    const cyskalyr::Vec3 candidates[2] = {centerOfMass_, mean};
    for (const cyskalyr::Vec3& c : candidates) {
        float inner = std::numeric_limits<float>::max();
        for (size_t f = 0; f < fc; ++f) {
            inner = (cyskalyr::min)(inner, offsets[f] - cyskalyr::dot(faces_[f].normal, c));
        }
        if (inner > data.innerRadius) { // false for NaN
            data.center = c;
            data.innerRadius = inner;
        }
    }
    if (!(data.innerRadius > 0.0f)) {
        data.center = mean;
        data.innerRadius = 0.0f;
    }
    data.vertexCount = static_cast<uint32_t>(vc);
    data.faceCount = static_cast<uint32_t>(fc);
    satData_ = std::move(data);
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
        return MassProperties{1e-6f, volume_, centerOfMass_, InertiaTensor{unitInertia_.matrix * (cyskalyr::max)(density, 0.0f)}};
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

        if (cyskalyr::abs(den) <= 1e-12f) {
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
