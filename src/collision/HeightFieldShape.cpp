#include "cyphys/collision/HeightFieldShape.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace cyphys {

namespace {

bool rayTriangleMT(
    const Vec3& v0,
    const Vec3& v1,
    const Vec3& v2,
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    float& outT,
    Vec3& outNormal) noexcept {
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
    outT = t;
    Vec3 n = e1.cross(e2).normalized(Vec3::unitY());
    if (n.dot(dir) > 0.0f) {
        n = -n;
    }
    outNormal = n;
    return true;
}

} // namespace

HeightFieldShape::HeightFieldShape(
    uint32_t width,
    uint32_t height,
    float cellSizeX,
    float cellSizeZ,
    std::vector<float> samples)
    : width_(width),
      height_(height),
      cellSizeX_(math::max(cellSizeX, 1e-4f)),
      cellSizeZ_(math::max(cellSizeZ, 1e-4f)),
      samples_(std::move(samples)) {
    flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
    if (width_ >= 2 && height_ >= 2 && samples_.size() >= static_cast<size_t>(width_) * height_) {
        float minH = std::numeric_limits<float>::max();
        float maxH = -std::numeric_limits<float>::max();
        for (size_t i = 0; i < static_cast<size_t>(width_) * height_; ++i) {
            minH = math::min(minH, samples_[i]);
            maxH = math::max(maxH, samples_[i]);
        }
        bounds_.min = {0.0f, minH, 0.0f};
        bounds_.max = {
            static_cast<float>(width_ - 1) * cellSizeX_,
            maxH,
            static_cast<float>(height_ - 1) * cellSizeZ_,
        };
    } else {
        bounds_ = Aabb3f::fromCenterExtents(Vec3::zero(), {0.01f, 0.01f, 0.01f});
    }
}

float HeightFieldShape::sampleAt(uint32_t ix, uint32_t iz) const noexcept {
    if (width_ == 0 || height_ == 0 || samples_.empty()) {
        return 0.0f;
    }
    const uint32_t cx = (std::min)(ix, width_ - 1);
    const uint32_t cz = (std::min)(iz, height_ - 1);
    return samples_[static_cast<size_t>(cz) * width_ + cx];
}

float HeightFieldShape::interpolateHeight(float x, float z) const noexcept {
    if (width_ < 2 || height_ < 2) {
        return 0.0f;
    }
    const float fx = math::clamp(x / cellSizeX_, 0.0f, static_cast<float>(width_ - 1) - 1e-5f);
    const float fz = math::clamp(z / cellSizeZ_, 0.0f, static_cast<float>(height_ - 1) - 1e-5f);
    const uint32_t ix = static_cast<uint32_t>(std::floor(fx));
    const uint32_t iz = static_cast<uint32_t>(std::floor(fz));
    const float tx = fx - static_cast<float>(ix);
    const float tz = fz - static_cast<float>(iz);

    const float h00 = sampleAt(ix, iz);
    const float h10 = sampleAt(ix + 1, iz);
    const float h01 = sampleAt(ix, iz + 1);
    const float h11 = sampleAt(ix + 1, iz + 1);

    if (tx + tz <= 1.0f) {
        return h00 + tx * (h10 - h00) + tz * (h01 - h00);
    }
    return h11 + (1.0f - tx) * (h01 - h11) + (1.0f - tz) * (h10 - h11);
}

MassProperties HeightFieldShape::computeMassProperties(float density) const noexcept {
    const Vec3 e = bounds_.extents();
    const float vol = math::max(8.0f * e.x * e.y * e.z, math::kEpsilon);
    const float mass = math::max(vol * density, math::kEpsilon);
    return MassProperties{mass, vol, bounds_.center(), InertiaTensor::box(mass, e)};
}

void HeightFieldShape::queryAabbLocal(
    const Aabb3f& queryBox,
    const std::function<void(const Vec3&, const Vec3&, const Vec3&, uint32_t)>& callback) const {
    if (width_ < 2 || height_ < 2 || !bounds_.overlaps(queryBox)) {
        return;
    }
    const int32_t minX = (std::max)(0, static_cast<int32_t>(std::floor(queryBox.min.x / cellSizeX_)));
    const int32_t maxX = (std::min)(static_cast<int32_t>(width_ - 2), static_cast<int32_t>(std::floor(queryBox.max.x / cellSizeX_)));
    const int32_t minZ = (std::max)(0, static_cast<int32_t>(std::floor(queryBox.min.z / cellSizeZ_)));
    const int32_t maxZ = (std::min)(static_cast<int32_t>(height_ - 2), static_cast<int32_t>(std::floor(queryBox.max.z / cellSizeZ_)));

    for (int32_t iz = minZ; iz <= maxZ; ++iz) {
        for (int32_t ix = minX; ix <= maxX; ++ix) {
            const float x0 = static_cast<float>(ix) * cellSizeX_;
            const float x1 = static_cast<float>(ix + 1) * cellSizeX_;
            const float z0 = static_cast<float>(iz) * cellSizeZ_;
            const float z1 = static_cast<float>(iz + 1) * cellSizeZ_;
            const Vec3 p00{x0, sampleAt(static_cast<uint32_t>(ix), static_cast<uint32_t>(iz)), z0};
            const Vec3 p10{x1, sampleAt(static_cast<uint32_t>(ix + 1), static_cast<uint32_t>(iz)), z0};
            const Vec3 p01{x0, sampleAt(static_cast<uint32_t>(ix), static_cast<uint32_t>(iz + 1)), z1};
            const Vec3 p11{x1, sampleAt(static_cast<uint32_t>(ix + 1), static_cast<uint32_t>(iz + 1)), z1};

            const uint32_t baseTri = static_cast<uint32_t>((iz * static_cast<int32_t>(width_ - 1) + ix) * 2);
            // CCW upward-facing (+Y normal) triangles
            callback(p00, p01, p10, baseTri);
            callback(p10, p01, p11, baseTri + 1);
        }
    }
}

bool HeightFieldShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    if (width_ < 2 || height_ < 2) {
        return false;
    }

    const Vec3 invDir{
        math::abs(dir.x) > 1e-30f ? 1.0f / dir.x : 1e30f,
        math::abs(dir.y) > 1e-30f ? 1.0f / dir.y : 1e30f,
        math::abs(dir.z) > 1e-30f ? 1.0f / dir.z : 1e30f,
    };
    float boxT = 0.0f;
    if (!bounds_.intersectRay(origin, invDir, maxT, boxT)) {
        return false;
    }

    Aabb3f segBox = Aabb3f::empty();
    segBox.expand(origin);
    segBox.expand(origin + dir * maxT);

    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};

    queryAabbLocal(segBox, [&](const Vec3& v0, const Vec3& v1, const Vec3& v2, uint32_t triId) {
        float t = 0.0f;
        Vec3 n = Vec3::unitY();
        if (rayTriangleMT(v0, v1, v2, origin, dir, bestT, t, n)) {
            if (!hit || t < bestT) {
                bestT = t;
                best.t = t;
                best.normal = n;
                best.subIndex = triId;
                best.materialSlotId = 0;
                hit = true;
            }
        }
    });

    if (hit) {
        outHit = best;
    }
    return hit;
}

} // namespace cyphys
