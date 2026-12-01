#include "cyphys/collision/HeightFieldShape.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace cyphys {

namespace {

// sin(0.02 rad): same dihedral threshold as the mesh cooker's default activeEdgeAngleThresholdRad.
constexpr float kActiveEdgeSinThreshold = 0.019998667f;
constexpr float kHugeT = 3.0e38f;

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
    if (cyskalyr::abs(det) <= 1e-10f) {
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

// Clamped cell index range [outMin, outMax] covering [lo, hi] along one axis (cells = sample count - 1).
// Clamps in float BEFORE casting, so huge / infinite / NaN bounds never hit the float->int UB.
bool cellRange(float lo, float hi, float cell, uint32_t cells, int32_t& outMin, int32_t& outMax) noexcept {
    const float last = static_cast<float>(cells - 1u);
    const float a = cyskalyr::clamp(cyskalyr::floor(lo / cell), 0.0f, last);
    const float b = cyskalyr::clamp(cyskalyr::floor(hi / cell), 0.0f, last);
    outMin = static_cast<int32_t>(a);
    outMax = static_cast<int32_t>(b);
    return outMin <= outMax;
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
      cellSizeX_((cyskalyr::max)(cellSizeX, 1e-4f)),
      cellSizeZ_((cyskalyr::max)(cellSizeZ, 1e-4f)),
      samples_(std::move(samples)) {
    flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
    if (width_ >= 2 && height_ >= 2 && samples_.size() >= static_cast<size_t>(width_) * height_) {
        float minH = std::numeric_limits<float>::max();
        float maxH = -std::numeric_limits<float>::max();
        for (size_t i = 0; i < static_cast<size_t>(width_) * height_; ++i) {
            minH = (cyskalyr::min)(minH, samples_[i]);
            maxH = (cyskalyr::max)(maxH, samples_[i]);
        }
        bounds_.min = {0.0f, minH, 0.0f};
        bounds_.max = {
            static_cast<float>(width_ - 1) * cellSizeX_,
            maxH,
            static_cast<float>(height_ - 1) * cellSizeZ_,
        };
    } else {
        // Not a usable grid: queries must treat it as empty.
        width_ = 0;
        height_ = 0;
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
    const float fx = cyskalyr::clamp(x / cellSizeX_, 0.0f, static_cast<float>(width_ - 1) - 1e-5f);
    const float fz = cyskalyr::clamp(z / cellSizeZ_, 0.0f, static_cast<float>(height_ - 1) - 1e-5f);
    const uint32_t ix = static_cast<uint32_t>(cyskalyr::floor(fx));
    const uint32_t iz = static_cast<uint32_t>(cyskalyr::floor(fz));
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
    const float vol = (cyskalyr::max)(8.0f * e.x * e.y * e.z, math::kEpsilon);
    const float mass = (cyskalyr::max)(vol * density, math::kEpsilon);
    return MassProperties{mass, vol, bounds_.center(), InertiaTensor::box(mass, e)};
}

Vec3 HeightFieldShape::gridPoint(int64_t ix, int64_t iz) const noexcept {
    return {
        static_cast<float>(ix) * cellSizeX_,
        sampleAt(static_cast<uint32_t>(ix), static_cast<uint32_t>(iz)),
        static_cast<float>(iz) * cellSizeZ_,
    };
}

// Cell (ix, iz) is split into T0 = (p00, p01, p10) and T1 = (p10, p01, p11) (CCW seen from +Y).
// For each local edge we look up the opposite vertex of the neighbouring triangle; the edge is active only
// when that vertex lies strictly behind this triangle's plane (convex ridge). Border edges stay active so a
// body sliding off the terrain edge never meets an invisible extension of the last triangle.
uint8_t HeightFieldShape::computeActiveEdges(uint32_t ix, uint32_t iz, uint32_t which) const noexcept {
    const int64_t x = ix;
    const int64_t z = iz;
    const int64_t lastX = static_cast<int64_t>(width_) - 1;
    const int64_t lastZ = static_cast<int64_t>(height_) - 1;

    Vec3 v[3];
    bool hasNeighbor[3];
    int64_t opp[3][2];
    if (which == 0u) {
        v[0] = gridPoint(x, z);
        v[1] = gridPoint(x, z + 1);
        v[2] = gridPoint(x + 1, z);
        hasNeighbor[0] = (x >= 1);          // left edge (x = ix): cell (ix-1, iz).T1
        opp[0][0] = x - 1; opp[0][1] = z + 1;
        hasNeighbor[1] = true;              // diagonal: same cell T1
        opp[1][0] = x + 1; opp[1][1] = z + 1;
        hasNeighbor[2] = (z >= 1);          // bottom edge (z = iz): cell (ix, iz-1).T1
        opp[2][0] = x + 1; opp[2][1] = z - 1;
    } else {
        v[0] = gridPoint(x + 1, z);
        v[1] = gridPoint(x, z + 1);
        v[2] = gridPoint(x + 1, z + 1);
        hasNeighbor[0] = true;              // diagonal: same cell T0
        opp[0][0] = x; opp[0][1] = z;
        hasNeighbor[1] = (z + 2 <= lastZ);  // top edge (z = iz+1): cell (ix, iz+1).T0
        opp[1][0] = x; opp[1][1] = z + 2;
        hasNeighbor[2] = (x + 2 <= lastX);  // right edge (x = ix+1): cell (ix+1, iz).T0
        opp[2][0] = x + 2; opp[2][1] = z;
    }

    const Vec3 n = (v[1] - v[0]).cross(v[2] - v[0]).normalized();
    uint8_t mask = 0x7u;
    for (int e = 0; e < 3; ++e) {
        if (!hasNeighbor[e]) continue;
        const Vec3 toOpp = (gridPoint(opp[e][0], opp[e][1]) - v[e]).normalized();
        const bool convexRidge = n.dot(toOpp) < -kActiveEdgeSinThreshold;
        if (!convexRidge) {
            mask = static_cast<uint8_t>(mask & ~(1u << e));
        }
    }
    return mask;
}

HeightFieldTriangle HeightFieldShape::cellTriangle(uint32_t ix, uint32_t iz, uint32_t which) const noexcept {
    HeightFieldTriangle t{};
    const int64_t x = ix;
    const int64_t z = iz;
    if (which == 0u) {
        t.v[0] = gridPoint(x, z);
        t.v[1] = gridPoint(x, z + 1);
        t.v[2] = gridPoint(x + 1, z);
    } else {
        t.v[0] = gridPoint(x + 1, z);
        t.v[1] = gridPoint(x, z + 1);
        t.v[2] = gridPoint(x + 1, z + 1);
    }
    t.triId = (iz * (width_ - 1) + ix) * 2u + which;
    t.activeEdges = computeActiveEdges(ix, iz, which);
    return t;
}

void HeightFieldShape::queryAabbLocal(
    const Aabb3f& queryBox,
    FunctionRef<void(const Vec3&, const Vec3&, const Vec3&, uint32_t)> callback) const {
    if (width_ < 2 || height_ < 2 || !bounds_.overlaps(queryBox)) {
        return;
    }
    int32_t minX = 0, maxX = 0, minZ = 0, maxZ = 0;
    if (!cellRange(queryBox.min.x, queryBox.max.x, cellSizeX_, width_ - 1, minX, maxX)
        || !cellRange(queryBox.min.z, queryBox.max.z, cellSizeZ_, height_ - 1, minZ, maxZ)) {
        return;
    }
    for (int32_t iz = minZ; iz <= maxZ; ++iz) {
        for (int32_t ix = minX; ix <= maxX; ++ix) {
            const Vec3 p00 = gridPoint(ix, iz);
            const Vec3 p10 = gridPoint(ix + 1, iz);
            const Vec3 p01 = gridPoint(ix, iz + 1);
            const Vec3 p11 = gridPoint(ix + 1, iz + 1);
            const uint32_t baseTri = (static_cast<uint32_t>(iz) * (width_ - 1) + static_cast<uint32_t>(ix)) * 2u;
            callback(p00, p01, p10, baseTri);
            callback(p10, p01, p11, baseTri + 1);
        }
    }
}

void HeightFieldShape::queryTrianglesLocal(
    const Aabb3f& queryBox,
    FunctionRef<void(const HeightFieldTriangle&)> callback) const {
    if (width_ < 2 || height_ < 2 || !bounds_.overlaps(queryBox)) {
        return;
    }
    int32_t minX = 0, maxX = 0, minZ = 0, maxZ = 0;
    if (!cellRange(queryBox.min.x, queryBox.max.x, cellSizeX_, width_ - 1, minX, maxX)
        || !cellRange(queryBox.min.z, queryBox.max.z, cellSizeZ_, height_ - 1, minZ, maxZ)) {
        return;
    }
    for (int32_t iz = minZ; iz <= maxZ; ++iz) {
        for (int32_t ix = minX; ix <= maxX; ++ix) {
            callback(cellTriangle(static_cast<uint32_t>(ix), static_cast<uint32_t>(iz), 0u));
            callback(cellTriangle(static_cast<uint32_t>(ix), static_cast<uint32_t>(iz), 1u));
        }
    }
}

bool HeightFieldShape::raycastBruteForceLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit) const {
    if (width_ < 2 || height_ < 2) {
        return false;
    }
    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};
    for (uint32_t iz = 0; iz + 1 < height_; ++iz) {
        for (uint32_t ix = 0; ix + 1 < width_; ++ix) {
            for (uint32_t w = 0; w < 2; ++w) {
                const HeightFieldTriangle tri = cellTriangle(ix, iz, w);
                float t = 0.0f;
                Vec3 n = Vec3::unitY();
                if (rayTriangleMT(tri.v[0], tri.v[1], tri.v[2], origin, dir, bestT, t, n)) {
                    if (!hit || t < bestT || (t == bestT && tri.triId < best.subIndex)) {
                        bestT = t;
                        best.t = t;
                        best.normal = n;
                        best.subIndex = tri.triId;
                        best.materialSlotId = 0;
                        hit = true;
                    }
                }
            }
        }
    }
    if (hit) {
        outHit = best;
    }
    return hit;
}

// Ray clipped against the heightfield bounds first (finite segment even for maxT = FLT_MAX / infinity),
// then a 2D DDA walks the cells pierced by the ray in order: O(cells crossed), early-out at the first cell
// whose exit distance is beyond the best hit.
bool HeightFieldShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    if (width_ < 2 || height_ < 2 || !(maxT >= 0.0f)) {
        return false;
    }

    // 1. Slab clip against slightly inflated bounds.
    const Vec3 ext = bounds_.extents();
    const float pad = 1e-4f * (1.0f + (cyskalyr::max)(ext.x, (cyskalyr::max)(ext.y, ext.z)));
    const Aabb3f box = bounds_.expanded(pad);
    float t0 = 0.0f;
    float t1 = (cyskalyr::min)(maxT, kHugeT);
    for (int a = 0; a < 3; ++a) {
        const float o = origin[a];
        const float d = dir[a];
        if (cyskalyr::abs(d) <= 1e-30f) {
            if (o < box.min[a] || o > box.max[a]) {
                return false;
            }
            continue;
        }
        const float inv = 1.0f / d;
        float ta = (box.min[a] - o) * inv;
        float tb = (box.max[a] - o) * inv;
        if (ta > tb) std::swap(ta, tb);
        t0 = (cyskalyr::max)(t0, ta);
        t1 = (cyskalyr::min)(t1, tb);
        if (t0 > t1) {
            return false;
        }
    }

    // 2. 2D DDA over the (x, z) cells.
    const int32_t lastIx = static_cast<int32_t>(width_) - 2;
    const int32_t lastIz = static_cast<int32_t>(height_) - 2;
    const Vec3 pStart = origin + dir * t0;
    int32_t ix = static_cast<int32_t>(cyskalyr::clamp(cyskalyr::floor(pStart.x / cellSizeX_), 0.0f, static_cast<float>(lastIx)));
    int32_t iz = static_cast<int32_t>(cyskalyr::clamp(cyskalyr::floor(pStart.z / cellSizeZ_), 0.0f, static_cast<float>(lastIz)));
    const int32_t stepX = (dir.x > 1e-30f) ? 1 : ((dir.x < -1e-30f) ? -1 : 0);
    const int32_t stepZ = (dir.z > 1e-30f) ? 1 : ((dir.z < -1e-30f) ? -1 : 0);

    auto nextBoundaryT = [&](int32_t cell, int32_t step, float cellSize, float o, float d) noexcept -> float {
        if (step == 0) return kHugeT;
        const float boundary = static_cast<float>(cell + (step > 0 ? 1 : 0)) * cellSize;
        return (boundary - o) / d;
    };

    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};
    const int64_t maxSteps = static_cast<int64_t>(width_) + static_cast<int64_t>(height_) + 4;
    for (int64_t s = 0; s < maxSteps; ++s) {
        const float tExitX = nextBoundaryT(ix, stepX, cellSizeX_, origin.x, dir.x);
        const float tExitZ = nextBoundaryT(iz, stepZ, cellSizeZ_, origin.z, dir.z);
        const float cellExit = (cyskalyr::min)(tExitX, tExitZ);

        for (uint32_t w = 0; w < 2; ++w) {
            const HeightFieldTriangle tri = cellTriangle(static_cast<uint32_t>(ix), static_cast<uint32_t>(iz), w);
            float t = 0.0f;
            Vec3 n = Vec3::unitY();
            if (rayTriangleMT(tri.v[0], tri.v[1], tri.v[2], origin, dir, bestT, t, n)) {
                if (!hit || t < bestT || (t == bestT && tri.triId < best.subIndex)) {
                    bestT = t;
                    best.t = t;
                    best.normal = n;
                    best.subIndex = tri.triId;
                    best.materialSlotId = 0;
                    hit = true;
                }
            }
        }

        if (hit && bestT < cellExit) break; // later cells only hold larger t
        if (cellExit > t1) break;            // left the clipped segment
        if (tExitX < tExitZ) {
            ix += stepX;
        } else {
            iz += stepZ;
        }
        if (ix < 0 || ix > lastIx || iz < 0 || iz > lastIz) break;
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

} // namespace cyphys
