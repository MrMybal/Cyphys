#include "cyphys/collision/HeightFieldShape.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "collision/BoxSweep.h"
#include "collision/RayTriangle.h"

namespace cyphys {

namespace {

// sin(0.02 rad): same dihedral threshold as the mesh cooker's default activeEdgeAngleThresholdRad.
constexpr float kActiveEdgeSinThreshold = 0.019998667f;
constexpr float kHugeT = 3.0e38f;

bool rayTriangleMT(
    const cyskalyr::Vec3& v0,
    const cyskalyr::Vec3& v1,
    const cyskalyr::Vec3& v2,
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    float& outT,
    cyskalyr::Vec3& outNormal) noexcept {
    const cyskalyr::Vec3 e1 = v1 - v0;
    const cyskalyr::Vec3 e2 = v2 - v0;
    const cyskalyr::Vec3 pvec = cyskalyr::cross(dir, e2);
    const float det = cyskalyr::dot(e1, pvec);
    if (cyskalyr::abs(det) <= 1e-6f) { // cm^2 (dir is unit)
        return false;
    }
    const float invDet = 1.0f / det;
    const cyskalyr::Vec3 tvec = origin - v0;
    const float u = cyskalyr::dot(tvec, pvec) * invDet;
    const float tolerance = rayTriangleTolerance(tvec, e1, e2, invDet);
    if (u < -tolerance || u > 1.0f + tolerance) {
        return false;
    }
    const cyskalyr::Vec3 qvec = cyskalyr::cross(tvec, e1);
    const float v = cyskalyr::dot(dir, qvec) * invDet;
    if (v < -tolerance || u + v > 1.0f + tolerance) {
        return false;
    }
    const float t = cyskalyr::dot(e2, qvec) * invDet;
    if (t < 0.0f || t > maxT) {
        return false;
    }
    outT = t;
    cyskalyr::Vec3 n = cyskalyr::normalizeOr(cyskalyr::cross(e1, e2), cyskalyr::Vec3::unitZ(), 1e-6f);
    if (cyskalyr::dot(n, dir) > 0.0f) {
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
    float cellSizeY,
    std::vector<float> samples,
    std::vector<uint16_t> cellMaterials)
    : width_(width),
      height_(height),
      cellSizeX_((cyskalyr::max)(cellSizeX, 1e-2f)),
      cellSizeY_((cyskalyr::max)(cellSizeY, 1e-2f)),
      samples_(std::move(samples)),
      cellMaterials_(std::move(cellMaterials)) {
    flags_ = ShapeFlag_ComplexCollision | ShapeFlag_VisibilityCollision;
    if (width_ >= 2 && height_ >= 2 && samples_.size() >= static_cast<size_t>(width_) * height_
        && (cellMaterials_.empty() || cellMaterials_.size() == static_cast<size_t>(width_ - 1) * (height_ - 1))) {
        hasHoles_ = std::find(cellMaterials_.begin(), cellMaterials_.end(), kHole) != cellMaterials_.end();
        computeBounds();
    } else {
        // Not a usable grid: queries must treat it as empty.
        width_ = 0;
        height_ = 0;
        cellMaterials_.clear();
        bounds_ = cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {1.0f, 1.0f, 1.0f});
    }
}

void HeightFieldShape::computeBounds() {
    float minH = std::numeric_limits<float>::max();
    float maxH = -std::numeric_limits<float>::max();
    if (!hasHoles_) {
        for (size_t i = 0; i < static_cast<size_t>(width_) * height_; ++i) {
            minH = (cyskalyr::min)(minH, samples_[i]);
            maxH = (cyskalyr::max)(maxH, samples_[i]);
        }
    } else {
        // The samples in the middle of a hole may be anything: some tools mark a hole with a huge height.
        for (uint32_t iy = 0; iy + 1 < height_; ++iy) {
            for (uint32_t ix = 0; ix + 1 < width_; ++ix) {
                if (isHole(ix, iy)) continue;
                for (const float h : {sampleAt(ix, iy), sampleAt(ix + 1, iy), sampleAt(ix, iy + 1), sampleAt(ix + 1, iy + 1)}) {
                    minH = (cyskalyr::min)(minH, h);
                    maxH = (cyskalyr::max)(maxH, h);
                }
            }
        }
        if (minH > maxH) {
            minH = maxH = 0.0f; // nothing but holes
        }
    }
    bounds_.lower = {0.0f, 0.0f, minH};
    bounds_.upper = {
        static_cast<float>(width_ - 1) * cellSizeX_,
        static_cast<float>(height_ - 1) * cellSizeY_,
        maxH,
    };
}

float HeightFieldShape::sampleAt(uint32_t ix, uint32_t iy) const noexcept {
    if (width_ == 0 || height_ == 0 || samples_.empty()) {
        return 0.0f;
    }
    const uint32_t cx = (std::min)(ix, width_ - 1);
    const uint32_t cy = (std::min)(iy, height_ - 1);
    return samples_[static_cast<size_t>(cy) * width_ + cx];
}

float HeightFieldShape::interpolateHeight(float x, float y) const noexcept {
    if (width_ < 2 || height_ < 2) {
        return 0.0f;
    }
    const float fx = cyskalyr::clamp(x / cellSizeX_, 0.0f, static_cast<float>(width_ - 1) - 1e-5f);
    const float fy = cyskalyr::clamp(y / cellSizeY_, 0.0f, static_cast<float>(height_ - 1) - 1e-5f);
    const uint32_t ix = static_cast<uint32_t>(cyskalyr::floor(fx));
    const uint32_t iy = static_cast<uint32_t>(cyskalyr::floor(fy));
    const float tx = fx - static_cast<float>(ix);
    const float ty = fy - static_cast<float>(iy);

    const float h00 = sampleAt(ix, iy);
    const float h10 = sampleAt(ix + 1, iy);
    const float h01 = sampleAt(ix, iy + 1);
    const float h11 = sampleAt(ix + 1, iy + 1);

    // The cell's diagonal runs from (ix + 1, iy) to (ix, iy + 1), as in cellTriangle.
    if (ty + tx <= 1.0f) {
        return h00 + ty * (h01 - h00) + tx * (h10 - h00);
    }
    return h11 + (1.0f - ty) * (h10 - h11) + (1.0f - tx) * (h01 - h11);
}

uint16_t HeightFieldShape::materialAt(float x, float y) const noexcept {
    const float fx = x / cellSizeX_;
    const float fy = y / cellSizeY_;
    if (width_ < 2 || height_ < 2 || !(fx >= 0.0f && fx <= static_cast<float>(width_ - 1))
        || !(fy >= 0.0f && fy <= static_cast<float>(height_ - 1))) {
        return kHole;
    }
    return cellMaterial((std::min)(static_cast<uint32_t>(fx), width_ - 2), (std::min)(static_cast<uint32_t>(fy), height_ - 2));
}

MassProperties HeightFieldShape::computeMassProperties(float density) const noexcept {
    const cyskalyr::Vec3 e = bounds_.extents();
    const float vol = (cyskalyr::max)(8.0f * e.x * e.y * e.z, 1.0f); // cm^3
    const float mass = (cyskalyr::max)(vol * density, 1e-6f);
    return MassProperties{mass, vol, bounds_.center(), InertiaTensor::box(mass, e)};
}

cyskalyr::Vec3 HeightFieldShape::gridPoint(int64_t ix, int64_t iy) const noexcept {
    return {
        static_cast<float>(ix) * cellSizeX_,
        static_cast<float>(iy) * cellSizeY_,
        sampleAt(static_cast<uint32_t>(ix), static_cast<uint32_t>(iy)),
    };
}

// Cell (ix, iy) is split along its diagonal p10-p01 into T0 = (p00, p10, p01) and T1 = (p01, p10, p11):
// cross(v1 - v0, v2 - v0) points up (+Z), clockwise seen from above.
// For each local edge we look up the opposite vertex of the neighbouring triangle; the edge is active only
// when that vertex lies strictly behind this triangle's plane (convex ridge). Border edges stay active so a
// body sliding off the terrain edge never meets an invisible extension of the last triangle; so do those of a hole.
uint8_t HeightFieldShape::computeActiveEdges(uint32_t ix, uint32_t iy, uint32_t which) const noexcept {
    const int64_t x = ix;
    const int64_t y = iy;
    const int64_t lastX = static_cast<int64_t>(width_) - 1;
    const int64_t lastY = static_cast<int64_t>(height_) - 1;

    cyskalyr::Vec3 v[3];
    bool hasNeighbor[3];
    int64_t opp[3][2];
    if (which == 0u) {
        v[0] = gridPoint(x, y);
        v[1] = gridPoint(x + 1, y);
        v[2] = gridPoint(x, y + 1);
        hasNeighbor[0] = (y >= 1) && !isHole(ix, iy - 1); // edge y = iy: cell (ix, iy-1).T1
        opp[0][0] = x + 1; opp[0][1] = y - 1;
        hasNeighbor[1] = true;              // diagonal: same cell T1
        opp[1][0] = x + 1; opp[1][1] = y + 1;
        hasNeighbor[2] = (x >= 1) && !isHole(ix - 1, iy); // edge x = ix: cell (ix-1, iy).T1
        opp[2][0] = x - 1; opp[2][1] = y + 1;
    } else {
        v[0] = gridPoint(x, y + 1);
        v[1] = gridPoint(x + 1, y);
        v[2] = gridPoint(x + 1, y + 1);
        hasNeighbor[0] = true;              // diagonal: same cell T0
        opp[0][0] = x; opp[0][1] = y;
        hasNeighbor[1] = (x + 2 <= lastX) && !isHole(ix + 1, iy); // edge x = ix+1: cell (ix+1, iy).T0
        opp[1][0] = x + 2; opp[1][1] = y;
        hasNeighbor[2] = (y + 2 <= lastY) && !isHole(ix, iy + 1); // edge y = iy+1: cell (ix, iy+1).T0
        opp[2][0] = x; opp[2][1] = y + 2;
    }

    const cyskalyr::Vec3 n = cyskalyr::normalizeOr(cyskalyr::cross(v[1] - v[0], v[2] - v[0]), cyskalyr::Vec3::zero(), 1e-6f);
    uint8_t mask = 0x7u;
    for (int e = 0; e < 3; ++e) {
        if (!hasNeighbor[e]) continue;
        const cyskalyr::Vec3 toOpp = cyskalyr::normalizeOr(gridPoint(opp[e][0], opp[e][1]) - v[e], cyskalyr::Vec3::zero(), 1e-6f);
        const bool convexRidge = cyskalyr::dot(n, toOpp) < -kActiveEdgeSinThreshold;
        if (!convexRidge) {
            mask = static_cast<uint8_t>(mask & ~(1u << e));
        }
    }
    return mask;
}

HeightFieldTriangle HeightFieldShape::cellTriangle(uint32_t ix, uint32_t iy, uint32_t which) const noexcept {
    HeightFieldTriangle t{};
    const int64_t x = ix;
    const int64_t y = iy;
    if (which == 0u) {
        t.v[0] = gridPoint(x, y);
        t.v[1] = gridPoint(x + 1, y);
        t.v[2] = gridPoint(x, y + 1);
    } else {
        t.v[0] = gridPoint(x, y + 1);
        t.v[1] = gridPoint(x + 1, y);
        t.v[2] = gridPoint(x + 1, y + 1);
    }
    t.triId = (iy * (width_ - 1) + ix) * 2u + which;
    t.activeEdges = computeActiveEdges(ix, iy, which);
    return t;
}

void HeightFieldShape::queryAabbLocal(
    const cyskalyr::Aabb& queryBox,
    FunctionRef<void(const cyskalyr::Vec3&, const cyskalyr::Vec3&, const cyskalyr::Vec3&, uint32_t)> callback) const {
    if (width_ < 2 || height_ < 2 || !cyskalyr::overlaps(bounds_, queryBox)) {
        return;
    }
    int32_t minX = 0, maxX = 0, minY = 0, maxY = 0;
    if (!cellRange(queryBox.lower.x, queryBox.upper.x, cellSizeX_, width_ - 1, minX, maxX)
        || !cellRange(queryBox.lower.y, queryBox.upper.y, cellSizeY_, height_ - 1, minY, maxY)) {
        return;
    }
    for (int32_t iy = minY; iy <= maxY; ++iy) {
        for (int32_t ix = minX; ix <= maxX; ++ix) {
            if (isHole(static_cast<uint32_t>(ix), static_cast<uint32_t>(iy))) continue;
            const cyskalyr::Vec3 p00 = gridPoint(ix, iy);
            const cyskalyr::Vec3 p10 = gridPoint(ix + 1, iy);
            const cyskalyr::Vec3 p01 = gridPoint(ix, iy + 1);
            const cyskalyr::Vec3 p11 = gridPoint(ix + 1, iy + 1);
            const uint32_t baseTri = (static_cast<uint32_t>(iy) * (width_ - 1) + static_cast<uint32_t>(ix)) * 2u;
            callback(p00, p10, p01, baseTri);
            callback(p01, p10, p11, baseTri + 1);
        }
    }
}

void HeightFieldShape::castBoxLocal(
    const cyskalyr::Aabb& box,
    const cyskalyr::Vec3& displacement,
    float maxFraction,
    FunctionRef<float(const cyskalyr::Vec3&, const cyskalyr::Vec3&, const cyskalyr::Vec3&, uint32_t)> callback) const {
    if (width_ < 2 || height_ < 2) {
        return;
    }
    const BoxSweep sweep(box, displacement, BoxSweep::reachOf(bounds_));
    float best = maxFraction;
    const cyskalyr::RayInterval inside = sweep.over(bounds_, best);
    if (!inside.hit) {
        return;
    }

    // Rows of cells across the main direction of the move, one after the other. While the box is over a row, it covers
    // a few cells of it: those are looked at, and of those, the ones as high as the box is there.
    const cyskalyr::Vec3& from = sweep.path.origin;
    const cyskalyr::Vec3& move = sweep.displacement;
    const float cell[2] = {cellSizeX_, cellSizeY_};
    const uint32_t cells[2] = {width_ - 1, height_ - 1};
    const int along = (cyskalyr::abs(move.x) * cellSizeY_ >= cyskalyr::abs(move.y) * cellSizeX_) ? 0 : 1;
    const int across = 1 - along;

    // What the box covers of an axis between two moments of the move.
    const auto covered = [&](int axis, float t0, float t1, float& lo, float& hi) {
        const float a = from[axis] + move[axis] * t0;
        const float b = from[axis] + move[axis] * t1;
        lo = (cyskalyr::min)(a, b) - sweep.half[axis];
        hi = (cyskalyr::max)(a, b) + sweep.half[axis];
    };

    float lo = 0.0f;
    float hi = 0.0f;
    covered(along, inside.entry, inside.exit, lo, hi);
    int32_t minRow = 0;
    int32_t maxRow = 0;
    if (!cellRange(lo, hi, cell[along], cells[along], minRow, maxRow)) {
        return;
    }
    const bool backwards = move[along] < 0.0f;
    for (int32_t k = 0; k <= maxRow - minRow; ++k) {
        const int32_t row = backwards ? maxRow - k : minRow + k;
        cyskalyr::Aabb strip = bounds_;
        strip.lower[along] = static_cast<float>(row) * cell[along];
        strip.upper[along] = static_cast<float>(row + 1) * cell[along];
        const cyskalyr::RayInterval over = sweep.over(strip, best);
        if (!over.hit) {
            continue; // beside, or beyond the best hit (then the next ones are too)
        }
        covered(across, over.entry, over.exit, lo, hi);
        int32_t minCell = 0;
        int32_t maxCell = 0;
        if (!cellRange(lo, hi, cell[across], cells[across], minCell, maxCell)) {
            continue;
        }
        float bottom = 0.0f;
        float top = 0.0f;
        covered(2, over.entry, over.exit, bottom, top);
        for (int32_t c = minCell; c <= maxCell; ++c) {
            const int32_t ix = (along == 0) ? row : c;
            const int32_t iy = (along == 0) ? c : row;
            if (isHole(static_cast<uint32_t>(ix), static_cast<uint32_t>(iy))) continue;
            const cyskalyr::Vec3 p00 = gridPoint(ix, iy);
            const cyskalyr::Vec3 p10 = gridPoint(ix + 1, iy);
            const cyskalyr::Vec3 p01 = gridPoint(ix, iy + 1);
            const cyskalyr::Vec3 p11 = gridPoint(ix + 1, iy + 1);
            const float diagonalLow = (cyskalyr::min)(p10.z, p01.z);
            const float diagonalHigh = (cyskalyr::max)(p10.z, p01.z);
            const uint32_t baseTri = (static_cast<uint32_t>(iy) * (width_ - 1) + static_cast<uint32_t>(ix)) * 2u;
            if ((cyskalyr::min)(p00.z, diagonalLow) <= top && (cyskalyr::max)(p00.z, diagonalHigh) >= bottom) {
                best = (cyskalyr::min)(best, callback(p00, p10, p01, baseTri));
            }
            if ((cyskalyr::min)(p11.z, diagonalLow) <= top && (cyskalyr::max)(p11.z, diagonalHigh) >= bottom) {
                best = (cyskalyr::min)(best, callback(p01, p10, p11, baseTri + 1));
            }
        }
    }
}

void HeightFieldShape::queryTrianglesLocal(
    const cyskalyr::Aabb& queryBox,
    FunctionRef<void(const HeightFieldTriangle&)> callback) const {
    if (width_ < 2 || height_ < 2 || !cyskalyr::overlaps(bounds_, queryBox)) {
        return;
    }
    int32_t minX = 0, maxX = 0, minY = 0, maxY = 0;
    if (!cellRange(queryBox.lower.x, queryBox.upper.x, cellSizeX_, width_ - 1, minX, maxX)
        || !cellRange(queryBox.lower.y, queryBox.upper.y, cellSizeY_, height_ - 1, minY, maxY)) {
        return;
    }
    for (int32_t iy = minY; iy <= maxY; ++iy) {
        for (int32_t ix = minX; ix <= maxX; ++ix) {
            if (isHole(static_cast<uint32_t>(ix), static_cast<uint32_t>(iy))) continue;
            callback(cellTriangle(static_cast<uint32_t>(ix), static_cast<uint32_t>(iy), 0u));
            callback(cellTriangle(static_cast<uint32_t>(ix), static_cast<uint32_t>(iy), 1u));
        }
    }
}

bool HeightFieldShape::raycastBruteForceLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit) const {
    if (width_ < 2 || height_ < 2) {
        return false;
    }
    bool hit = false;
    float bestT = maxT;
    LocalRayHit best{};
    for (uint32_t iy = 0; iy + 1 < height_; ++iy) {
        for (uint32_t ix = 0; ix + 1 < width_; ++ix) {
            if (isHole(ix, iy)) continue;
            for (uint32_t w = 0; w < 2; ++w) {
                const HeightFieldTriangle tri = cellTriangle(ix, iy, w);
                float t = 0.0f;
                cyskalyr::Vec3 n = cyskalyr::Vec3::unitZ();
                if (rayTriangleMT(tri.v[0], tri.v[1], tri.v[2], origin, dir, bestT, t, n)) {
                    if (!hit || t < bestT || (t == bestT && tri.triId < best.subIndex)) {
                        bestT = t;
                        best.t = t;
                        best.normal = n;
                        best.subIndex = tri.triId;
                        best.materialSlotId = triangleMaterial(tri.triId);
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
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    if (width_ < 2 || height_ < 2 || !(maxT >= 0.0f)) {
        return false;
    }

    // 1. Slab clip against slightly inflated bounds.
    const cyskalyr::Vec3 ext = bounds_.extents();
    const float pad = 1e-4f * (100.0f + (cyskalyr::max)(ext.x, (cyskalyr::max)(ext.y, ext.z))); // 1 um + relative
    const cyskalyr::Aabb box = cyskalyr::inflated(bounds_, pad);
    float t0 = 0.0f;
    float t1 = (cyskalyr::min)(maxT, kHugeT);
    for (int a = 0; a < 3; ++a) {
        const float o = origin[a];
        const float d = dir[a];
        if (cyskalyr::abs(d) <= 1e-30f) {
            if (o < box.lower[a] || o > box.upper[a]) {
                return false;
            }
            continue;
        }
        const float inv = 1.0f / d;
        float ta = (box.lower[a] - o) * inv;
        float tb = (box.upper[a] - o) * inv;
        if (ta > tb) std::swap(ta, tb);
        t0 = (cyskalyr::max)(t0, ta);
        t1 = (cyskalyr::min)(t1, tb);
        if (t0 > t1) {
            return false;
        }
    }

    // 2. 2D DDA over the (x, y) cells.
    const int32_t lastIx = static_cast<int32_t>(width_) - 2;
    const int32_t lastIy = static_cast<int32_t>(height_) - 2;
    const cyskalyr::Vec3 pStart = origin + dir * t0;
    int32_t ix = static_cast<int32_t>(cyskalyr::clamp(cyskalyr::floor(pStart.x / cellSizeX_), 0.0f, static_cast<float>(lastIx)));
    int32_t iy = static_cast<int32_t>(cyskalyr::clamp(cyskalyr::floor(pStart.y / cellSizeY_), 0.0f, static_cast<float>(lastIy)));
    const int32_t stepX = (dir.x > 1e-30f) ? 1 : ((dir.x < -1e-30f) ? -1 : 0);
    const int32_t stepY = (dir.y > 1e-30f) ? 1 : ((dir.y < -1e-30f) ? -1 : 0);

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
        const float tExitY = nextBoundaryT(iy, stepY, cellSizeY_, origin.y, dir.y);
        const float cellExit = (cyskalyr::min)(tExitX, tExitY);

        const bool hole = isHole(static_cast<uint32_t>(ix), static_cast<uint32_t>(iy));
        for (uint32_t w = 0; w < 2 && !hole; ++w) {
            const HeightFieldTriangle tri = cellTriangle(static_cast<uint32_t>(ix), static_cast<uint32_t>(iy), w);
            float t = 0.0f;
            cyskalyr::Vec3 n = cyskalyr::Vec3::unitZ();
            if (rayTriangleMT(tri.v[0], tri.v[1], tri.v[2], origin, dir, bestT, t, n)) {
                if (!hit || t < bestT || (t == bestT && tri.triId < best.subIndex)) {
                    bestT = t;
                    best.t = t;
                    best.normal = n;
                    best.subIndex = tri.triId;
                    best.materialSlotId = triangleMaterial(tri.triId);
                    hit = true;
                }
            }
        }

        if (hit && bestT < cellExit) break; // later cells only hold larger t
        if (cellExit > t1) break;            // left the clipped segment
        if (tExitX < tExitY) {
            ix += stepX;
        } else {
            iy += stepY;
        }
        if (ix < 0 || ix > lastIx || iy < 0 || iy > lastIy) break;
    }

    if (hit) {
        outHit = best;
    }
    return hit;
}

} // namespace cyphys
