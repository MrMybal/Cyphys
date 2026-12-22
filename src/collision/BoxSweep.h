#pragma once

#include <cyskalyr/geom/Aabb.h>
#include <cyskalyr/geom/Intersections.h>
#include <cyskalyr/geom/Ray.h>
#include <cyskalyr/linear/Vec3.h>

namespace cyphys {

/// A box moved in a straight line, tested against the boxes of a tree or of a grid. The moving box meets a box exactly
/// when the path of its centre meets that box grown by its half size: the test is the one of a ray, and what it gives is
/// the fraction of the displacement at which the two boxes start to touch.
struct BoxSweep {
    cyskalyr::RaySlabs path;       ///< of the centre, from 0 (start) to 1 (end)
    cyskalyr::Vec3 displacement;
    cyskalyr::Vec3 half;           ///< half size of the box, and the rounding of the tests

    /// `reach`: the largest coordinate of the boxes it is tested against, per axis. The half size is grown by the
    /// rounding of coordinates that large: a box is never missed.
    BoxSweep(const cyskalyr::Aabb& box, const cyskalyr::Vec3& move, const cyskalyr::Vec3& reach) noexcept
        : displacement(move) {
        const cyskalyr::Vec3 center = box.center();
        cyskalyr::Ray ray;
        ray.origin = center;
        ray.direction = move; // not a unit vector: the distances along it are fractions of the displacement
        path = cyskalyr::raySlabs(ray);
        constexpr float kRounding = 8.0f * 1.1920929e-7f;
        half = box.extents() + (cyskalyr::abs(center) + cyskalyr::abs(move) + reach) * kRounding;
    }

    /// The largest coordinate of a box, per axis: the `reach` of a tree whose boxes are inside of it.
    [[nodiscard]] static cyskalyr::Vec3 reachOf(const cyskalyr::Aabb& bounds) noexcept {
        const cyskalyr::Vec3 lower = cyskalyr::abs(bounds.lower);
        const cyskalyr::Vec3 upper = cyskalyr::abs(bounds.upper);
        return {(cyskalyr::max)(lower.x, upper.x), (cyskalyr::max)(lower.y, upper.y), (cyskalyr::max)(lower.z, upper.z)};
    }

    /// Where the moving box is over `box`, no farther than the fraction `limit`.
    [[nodiscard]] cyskalyr::RayInterval over(const cyskalyr::Aabb& box, float limit) const noexcept {
        return cyskalyr::intersect(path, cyskalyr::Aabb{box.lower - half, box.upper + half}, limit);
    }
};

} // namespace cyphys
