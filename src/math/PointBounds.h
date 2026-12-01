#pragma once

#include <cyskalyr/batch/Kernels.h>
#include <cyskalyr/geom/Aabb.h>
#include <cyskalyr/linear/Vec3.h>

#include <cstddef>
#include <cstring>

namespace cyphys::detail {

/// Bounds of `count` points stored `strideBytes` apart (an array of Vec3, or one Vec3 member of each element
/// of an array of structures), computed by cyskalyr::boundsOfPoints, which reads separate x / y / z arrays:
/// the points are copied 256 at a time into arrays on the stack (no allocation). 0.7 ns per point against
/// 2.6 for a loop of Aabb::expand. Coordinates that are NaN are skipped; the empty box for no point.
[[nodiscard]] inline cyskalyr::Aabb boundsOfPoints(const void* first, size_t count, size_t strideBytes) noexcept {
    constexpr size_t kChunk = 256;
    alignas(64) float x[kChunk];
    alignas(64) float y[kChunk];
    alignas(64) float z[kChunk];
    const auto* bytes = static_cast<const unsigned char*>(first);
    cyskalyr::Aabb box{};
    for (size_t start = 0; start < count; start += kChunk) {
        const size_t n = (count - start < kChunk) ? count - start : kChunk;
        for (size_t i = 0; i < n; ++i) {
            cyskalyr::Vec3 p;
            std::memcpy(&p, bytes + (start + i) * strideBytes, sizeof(p));
            x[i] = p.x;
            y[i] = p.y;
            z[i] = p.z;
        }
        box.expand(cyskalyr::boundsOfPoints(cyskalyr::ConstVec3Soa{x, y, z}, n));
    }
    return box;
}

[[nodiscard]] inline cyskalyr::Aabb boundsOfPoints(const cyskalyr::Vec3* points, size_t count) noexcept {
    return boundsOfPoints(points, count, sizeof(cyskalyr::Vec3));
}

} // namespace cyphys::detail
