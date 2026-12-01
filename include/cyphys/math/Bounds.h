#pragma once

#include "cyphys/math/Quat.h"

#include <cyskalyr/geom/Aabb.h>
#include <cyskalyr/geom/Intersections.h>
#include <cyskalyr/geom/Ray.h>
#include <cyskalyr/linear/Transform.h>

#include <limits>

#include "cyphys/math/FpStrictBegin.h"

namespace cyphys {

struct Aabb3f {
    Vec3 min{
        std::numeric_limits<float>::max(),
        std::numeric_limits<float>::max(),
        std::numeric_limits<float>::max(),
    };
    Vec3 max{
        -std::numeric_limits<float>::max(),
        -std::numeric_limits<float>::max(),
        -std::numeric_limits<float>::max(),
    };

    [[nodiscard]] static constexpr Aabb3f empty() noexcept { return Aabb3f{}; }

    /// The same box as CySkalyr's type (until the public API uses CySkalyr's types, phase 3). An empty
    /// box keeps Cyphys' +-FLT_MAX corners: CySkalyr sees it as empty too (lower > upper).
    [[nodiscard]] constexpr cyskalyr::Aabb toSkalyr() const noexcept { return {min.toSkalyr(), max.toSkalyr()}; }
    [[nodiscard]] static constexpr Aabb3f fromSkalyr(const cyskalyr::Aabb& b) noexcept {
        return {Vec3::fromSkalyr(b.lower), Vec3::fromSkalyr(b.upper)};
    }

    [[nodiscard]] static constexpr Aabb3f fromCenterExtents(const Vec3& center, const Vec3& halfExtents) noexcept {
        return fromSkalyr(cyskalyr::Aabb::fromCenterExtents(center.toSkalyr(), halfExtents.toSkalyr()));
    }

    [[nodiscard]] bool isValid() const noexcept {
        return min.x <= max.x && min.y <= max.y && min.z <= max.z;
    }

    void expand(const Vec3& p) noexcept {
        cyskalyr::Aabb b = toSkalyr();
        b.expand(p.toSkalyr());
        *this = fromSkalyr(b);
    }

    void expand(const Aabb3f& other) noexcept {
        *this = merge(*this, other);
    }

    [[nodiscard]] Aabb3f expanded(float margin) const noexcept {
        return fromSkalyr(cyskalyr::inflated(toSkalyr(), margin));
    }

    [[nodiscard]] Vec3 center() const noexcept { return Vec3::fromSkalyr(toSkalyr().center()); }
    [[nodiscard]] Vec3 extents() const noexcept { return Vec3::fromSkalyr(toSkalyr().extents()); }
    [[nodiscard]] Vec3 size() const noexcept { return Vec3::fromSkalyr(toSkalyr().size()); }

    /// 0 for an empty box.
    [[nodiscard]] float surfaceArea() const noexcept {
        return isValid() ? toSkalyr().surfaceArea() : 0.0f;
    }

    [[nodiscard]] bool overlaps(const Aabb3f& o) const noexcept { return cyskalyr::overlaps(toSkalyr(), o.toSkalyr()); }
    [[nodiscard]] bool contains(const Aabb3f& o) const noexcept { return cyskalyr::contains(toSkalyr(), o.toSkalyr()); }
    [[nodiscard]] bool contains(const Vec3& p) const noexcept { return cyskalyr::contains(toSkalyr(), p.toSkalyr()); }

    [[nodiscard]] Aabb3f transformed(const Transform& tf) const noexcept {
        const cyskalyr::Transform t(tf.position.toSkalyr(), tf.rotation.toSkalyr());
        return fromSkalyr(cyskalyr::transformed(t, toSkalyr()));
    }

    /// Ray (origin, 1 / direction, as cyskalyr::raySlabs makes it) against the closed box: the entry
    /// distance, 0 when the origin is inside. Misses beyond maxT.
    [[nodiscard]] bool intersectRay(const Vec3& origin, const Vec3& invDir, float maxT, float& outTMin) const noexcept {
        const cyskalyr::RayInterval span =
            cyskalyr::intersect(cyskalyr::RaySlabs{origin.toSkalyr(), invDir.toSkalyr()}, toSkalyr(), maxT);
        if (span.hit) outTMin = span.entry;
        return span.hit;
    }

    [[nodiscard]] static Aabb3f merge(const Aabb3f& a, const Aabb3f& b) noexcept {
        return fromSkalyr(cyskalyr::merged(a.toSkalyr(), b.toSkalyr()));
    }
};

struct Aabb3d {
    Vec3d min{
        std::numeric_limits<double>::max(),
        std::numeric_limits<double>::max(),
        std::numeric_limits<double>::max(),
    };
    Vec3d max{
        -std::numeric_limits<double>::max(),
        -std::numeric_limits<double>::max(),
        -std::numeric_limits<double>::max(),
    };

    [[nodiscard]] static constexpr Aabb3d empty() noexcept { return Aabb3d{}; }

    /// The same box as CySkalyr's type (until the public API uses CySkalyr's types, phase 3).
    [[nodiscard]] constexpr cyskalyr::DAabb toSkalyr() const noexcept { return {min.toSkalyr(), max.toSkalyr()}; }
    [[nodiscard]] static constexpr Aabb3d fromSkalyr(const cyskalyr::DAabb& b) noexcept {
        return {Vec3d::fromSkalyr(b.lower), Vec3d::fromSkalyr(b.upper)};
    }

    [[nodiscard]] static constexpr Aabb3d fromCenterExtents(const Vec3d& center, const Vec3d& halfExtents) noexcept {
        return fromSkalyr(cyskalyr::DAabb::fromCenterExtents(center.toSkalyr(), halfExtents.toSkalyr()));
    }

    [[nodiscard]] bool isValid() const noexcept {
        return min.x <= max.x && min.y <= max.y && min.z <= max.z;
    }

    void expand(const Vec3d& p) noexcept {
        cyskalyr::DAabb b = toSkalyr();
        b.expand(p.toSkalyr());
        *this = fromSkalyr(b);
    }

    void expand(const Aabb3d& other) noexcept {
        *this = merge(*this, other);
    }

    [[nodiscard]] Aabb3d expanded(double margin) const noexcept {
        return fromSkalyr(cyskalyr::inflated(toSkalyr(), margin));
    }

    [[nodiscard]] Vec3d center() const noexcept { return Vec3d::fromSkalyr(toSkalyr().center()); }
    [[nodiscard]] Vec3d extents() const noexcept { return Vec3d::fromSkalyr(toSkalyr().extents()); }

    /// 0 for an empty box.
    [[nodiscard]] double surfaceArea() const noexcept {
        return isValid() ? toSkalyr().surfaceArea() : 0.0;
    }

    [[nodiscard]] bool overlaps(const Aabb3d& o) const noexcept { return cyskalyr::overlaps(toSkalyr(), o.toSkalyr()); }
    [[nodiscard]] bool contains(const Aabb3d& o) const noexcept { return cyskalyr::contains(toSkalyr(), o.toSkalyr()); }
    [[nodiscard]] bool contains(const Vec3d& p) const noexcept { return cyskalyr::contains(toSkalyr(), p.toSkalyr()); }

    /// Ray (origin, 1 / direction, as cyskalyr::raySlabs makes it) against the closed box.
    [[nodiscard]] bool intersectRay(const Vec3d& origin, const Vec3d& invDir, double maxT, double& outTMin) const noexcept {
        const cyskalyr::DRayInterval span =
            cyskalyr::intersect(cyskalyr::DRaySlabs{origin.toSkalyr(), invDir.toSkalyr()}, toSkalyr(), maxT);
        if (span.hit) outTMin = span.entry;
        return span.hit;
    }

    [[nodiscard]] static Aabb3d merge(const Aabb3d& a, const Aabb3d& b) noexcept {
        return fromSkalyr(cyskalyr::merged(a.toSkalyr(), b.toSkalyr()));
    }
};

} // namespace cyphys

#include "cyphys/math/FpStrictEnd.h"
