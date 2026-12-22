#pragma once

#include <cyskalyr/linear/Vec3.h>

namespace cyphys {

/// How far outside of a triangle (in barycentric coordinates) a ray may pass and still hit it, so that a ray aimed at
/// the edge of two triangles never goes between them. That is the rounding of the test itself: it grows with the
/// distance of the origin of the ray (tvec, from a vertex to the origin), a few hundredths of a millimetre at 100 m.
/// Bounded for the rays that graze the triangle, of which it would accept too much.
[[nodiscard]] inline float rayTriangleTolerance(
    const cyskalyr::Vec3& tvec,
    const cyskalyr::Vec3& e1,
    const cyskalyr::Vec3& e2,
    float invDet) noexcept {
    const float reach = cyskalyr::abs(tvec.x) + cyskalyr::abs(tvec.y) + cyskalyr::abs(tvec.z);
    const float edges = cyskalyr::abs(e1.x) + cyskalyr::abs(e1.y) + cyskalyr::abs(e1.z)
        + cyskalyr::abs(e2.x) + cyskalyr::abs(e2.y) + cyskalyr::abs(e2.z);
    return (cyskalyr::min)(1e-6f + 2.5e-7f * reach * edges * cyskalyr::abs(invDet), 1e-3f);
}

} // namespace cyphys
