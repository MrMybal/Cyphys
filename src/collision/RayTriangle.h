#pragma once

#include <cyskalyr/linear/Vec3.h>

namespace cyphys {

/// How far outside of a triangle (in barycentric coordinates) a ray may pass and still hit it, at most.
constexpr float kMaxRayTriangleTolerance = 1e-3f;

/// The same for one ray, so that a ray aimed at the edge of two triangles never goes between them. That is the rounding
/// of the test itself: it grows with the distance of the origin of the ray (tvec, from a vertex to the origin), a few
/// hundredths of a millimetre at 100 m. Bounded for the rays that graze the triangle, of which it would accept too much.
/// Not inline: few rays need it, and it would weigh on the loop over the triangles.
[[nodiscard]] float rayTriangleTolerance(
    const cyskalyr::Vec3& tvec,
    const cyskalyr::Vec3& e1,
    const cyskalyr::Vec3& e2,
    float invDet) noexcept;

/// Whether a ray passes beside a triangle: one of its barycentric coordinates, `low`, is under 0, or `high` is over 1,
/// by more than the tolerance.
[[nodiscard]] inline bool rayBesideTriangle(
    float low,
    float high,
    const cyskalyr::Vec3& tvec,
    const cyskalyr::Vec3& e1,
    const cyskalyr::Vec3& e2,
    float invDet) noexcept {
    if (low < -kMaxRayTriangleTolerance || high > 1.0f + kMaxRayTriangleTolerance) {
        return true;
    }
    if (low >= 0.0f && high <= 1.0f) {
        return false;
    }
    const float tolerance = rayTriangleTolerance(tvec, e1, e2, invDet);
    return low < -tolerance || high > 1.0f + tolerance;
}

} // namespace cyphys
