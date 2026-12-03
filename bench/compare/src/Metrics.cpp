#include "Metrics.h"

#include "MathUtil.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <type_traits>

namespace cmp {
namespace {

double terrainSurface(const Checks& c, double x, double y) {
    const int n = c.terrainCells;
    double fx = (x - c.terrainOriginX) / c.terrainCell;
    double fy = (y - c.terrainOriginY) / c.terrainCell;
    int ix = static_cast<int>(std::floor(fx));
    int iy = static_cast<int>(std::floor(fy));
    if (ix < 0 || iy < 0 || ix >= n || iy >= n) return -std::numeric_limits<double>::infinity();
    fx -= ix;
    fy -= iy;
    auto h = [&](int i, int j) { return static_cast<double>(c.terrainHeights[static_cast<size_t>(i * (n + 1) + j)]); };
    const double h00 = h(ix, iy), h10 = h(ix + 1, iy), h01 = h(ix, iy + 1), h11 = h(ix + 1, iy + 1);
    // Triangles (00, 10, 01) and (10, 11, 01), as Scenes.cpp builds them.
    if (fx + fy <= 1.0) return h00 + fx * (h10 - h00) + fy * (h01 - h00);
    return h11 + (1.0 - fx) * (h01 - h11) + (1.0 - fy) * (h10 - h11);
}

/// Lowest point of a body's shape in world space.
Vec3d lowestPoint(const ShapeDesc& shape, const BodyState& b) {
    const Q q = toQ(b.rotation);
    const Vec3d& p = b.position;
    switch (shape.kind) {
    case ShapeKind::Sphere: return {p.x, p.y, p.z - shape.radius};
    case ShapeKind::Box: {
        const auto& h = shape.halfExtents;
        const Vec3d ax = qrotate(q, {1.0, 0.0, 0.0});
        const Vec3d ay = qrotate(q, {0.0, 1.0, 0.0});
        const Vec3d az = qrotate(q, {0.0, 0.0, 1.0});
        // Corner along -Z: each axis taken with the sign that lowers it.
        const Vec3d c = add(add(mul(ax, ax.z > 0.0 ? -h.x : h.x), mul(ay, ay.z > 0.0 ? -h.y : h.y)),
                            mul(az, az.z > 0.0 ? -h.z : h.z));
        return add(p, c);
    }
    case ShapeKind::Capsule: {
        const Vec3d az = qrotate(q, {0.0, 0.0, 1.0});
        const Vec3d end = mul(az, az.z > 0.0 ? -shape.halfHeight : shape.halfHeight);
        return {p.x + end.x, p.y + end.y, p.z + end.z - shape.radius};
    }
    case ShapeKind::ConvexHull: {
        Vec3d best{p.x, p.y, std::numeric_limits<double>::infinity()};
        for (const auto& v : shape.points) {
            const Vec3d w = add(p, qrotate(q, toD(v)));
            if (w.z < best.z) best = w;
        }
        return best;
    }
    case ShapeKind::TriangleMesh: break;
    }
    return p;
}

void hashBytes(uint64_t& h, const void* data, size_t size) {
    const auto* bytes = static_cast<const unsigned char*>(data);
    for (size_t i = 0; i < size; ++i) {
        h ^= bytes[i];
        h *= 0x100000001B3ull;
    }
}

template <typename T> void hashValue(uint64_t& h, T v) {
    if constexpr (std::is_floating_point_v<T>) {
        if (v == T(0)) v = T(0); // -0 and +0 hash alike
    }
    hashBytes(h, &v, sizeof(v));
}

bool finite(const BodyState& b) {
    return std::isfinite(b.position.x) && std::isfinite(b.position.y) && std::isfinite(b.position.z) &&
           std::isfinite(b.linearVelocity.x) && std::isfinite(b.linearVelocity.y) && std::isfinite(b.linearVelocity.z) &&
           std::isfinite(b.rotation.w);
}

} // namespace

JointAnchors computeJointAnchors(const Scene& scene) {
    JointAnchors a;
    for (const auto& j : scene.joints) {
        const auto& A = scene.bodies[j.bodyA];
        const auto& B = scene.bodies[j.bodyB];
        a.localA.push_back(qrotate(qconj(toQ(A.rotation)), sub(j.anchor, A.position)));
        a.localB.push_back(qrotate(qconj(toQ(B.rotation)), sub(j.anchor, B.position)));
    }
    return a;
}

Quality evaluateQuality(const Scene& scene, const JointAnchors& anchors, const std::vector<BodyState>& states) {
    Quality q;
    const auto& c = scene.checks;
    double penetrationSum = 0.0;
    int penetrationCount = 0;
    double speedSum = 0.0;
    uint64_t hash = 0xCBF29CE484222325ull;
    for (size_t i = 0; i < scene.bodies.size() && i < states.size(); ++i) {
        const auto& desc = scene.bodies[i];
        const auto& b = states[i];
        hashValue(hash, b.position.x);
        hashValue(hash, b.position.y);
        hashValue(hash, b.position.z);
        hashValue(hash, b.rotation.x);
        hashValue(hash, b.rotation.y);
        hashValue(hash, b.rotation.z);
        hashValue(hash, b.rotation.w);
        hashValue(hash, b.linearVelocity.x);
        hashValue(hash, b.linearVelocity.y);
        hashValue(hash, b.linearVelocity.z);
        hashValue(hash, b.angularVelocity.x);
        hashValue(hash, b.angularVelocity.y);
        hashValue(hash, b.angularVelocity.z);
        hashValue(hash, static_cast<uint8_t>(b.sleeping));
        if (desc.motion != Motion::Dynamic) continue;
        ++q.dynamicBodies;
        if (!finite(b)) {
            ++q.nonFinite;
            continue;
        }
        const double speed = length(toD(b.linearVelocity));
        speedSum += speed;
        q.speedMax = std::max(q.speedMax, speed);
        if (b.sleeping) ++q.sleeping;

        if (c.flatGround || c.terrain) {
            const Vec3d low = lowestPoint(scene.shapes[desc.shape], b);
            const double surface = c.terrain ? terrainSurface(c, low.x, low.y) : c.groundZ;
            if (std::isfinite(surface)) {
                const double depth = std::max(0.0, surface - low.z);
                penetrationSum += depth;
                ++penetrationCount;
                q.penetrationMax = std::max(q.penetrationMax, depth);
                const double centerSurface = c.terrain ? terrainSurface(c, b.position.x, b.position.y) : c.groundZ;
                if (std::isfinite(centerSurface) && b.position.z < centerSurface) ++q.fellThrough;
            }
        }
        const double moved = length(sub(b.position, desc.position));
        if (c.displacedThreshold > 0.0 && moved > c.displacedThreshold) ++q.displaced;
        if (static_cast<int>(i) == c.trackedBody) q.trackedDrift = moved;
        if (c.ccdWall && b.position.x > c.wallX) ++q.tunneled;
    }
    if (q.dynamicBodies - q.nonFinite > 0) q.speedMean = speedSum / (q.dynamicBodies - q.nonFinite);
    if (penetrationCount > 0) q.penetrationMean = penetrationSum / penetrationCount;

    double jointSum = 0.0;
    for (size_t k = 0; k < scene.joints.size(); ++k) {
        const auto& j = scene.joints[k];
        const auto& A = states[j.bodyA];
        const auto& B = states[j.bodyB];
        const Vec3d wa = add(A.position, qrotate(toQ(A.rotation), anchors.localA[k]));
        const Vec3d wb = add(B.position, qrotate(toQ(B.rotation), anchors.localB[k]));
        const double e = length(sub(wa, wb));
        if (!std::isfinite(e)) continue;
        jointSum += e;
        q.jointErrorMax = std::max(q.jointErrorMax, e);
    }
    if (!scene.joints.empty()) q.jointErrorMean = jointSum / static_cast<double>(scene.joints.size());
    q.stateHash = hash;
    return q;
}

void accumulatePeaks(Quality& peaks, const Quality& s) {
    peaks.penetrationMax = std::max(peaks.penetrationMax, s.penetrationMax);
    peaks.penetrationMean = std::max(peaks.penetrationMean, s.penetrationMean);
    peaks.jointErrorMax = std::max(peaks.jointErrorMax, s.jointErrorMax);
    peaks.jointErrorMean = std::max(peaks.jointErrorMean, s.jointErrorMean);
    peaks.speedMax = std::max(peaks.speedMax, s.speedMax);
    peaks.nonFinite = std::max(peaks.nonFinite, s.nonFinite);
}

} // namespace cmp
