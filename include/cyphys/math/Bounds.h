#pragma once

#include "cyphys/math/Quat.h"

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

    [[nodiscard]] static constexpr Aabb3f fromCenterExtents(const Vec3& center, const Vec3& halfExtents) noexcept {
        return {center - halfExtents, center + halfExtents};
    }

    [[nodiscard]] bool isValid() const noexcept {
        return min.x <= max.x && min.y <= max.y && min.z <= max.z;
    }

    void expand(const Vec3& p) noexcept {
        min = minVec(min, p);
        max = maxVec(max, p);
    }

    void expand(const Aabb3f& other) noexcept {
        min = minVec(min, other.min);
        max = maxVec(max, other.max);
    }

    [[nodiscard]] Aabb3f expanded(float margin) const noexcept {
        const Vec3 m{margin, margin, margin};
        return {min - m, max + m};
    }

    [[nodiscard]] Vec3 center() const noexcept {
        return (min + max) * 0.5f;
    }

    [[nodiscard]] Vec3 extents() const noexcept {
        return (max - min) * 0.5f;
    }

    [[nodiscard]] Vec3 size() const noexcept {
        return max - min;
    }

    [[nodiscard]] float surfaceArea() const noexcept {
        const Vec3 d = max - min;
        if (d.x < 0.0f || d.y < 0.0f || d.z < 0.0f) {
            return 0.0f;
        }
        return 2.0f * (d.x * d.y + d.y * d.z + d.z * d.x);
    }

    [[nodiscard]] bool overlaps(const Aabb3f& o) const noexcept {
        return min.x <= o.max.x && max.x >= o.min.x
            && min.y <= o.max.y && max.y >= o.min.y
            && min.z <= o.max.z && max.z >= o.min.z;
    }

    [[nodiscard]] bool contains(const Aabb3f& o) const noexcept {
        return min.x <= o.min.x && max.x >= o.max.x
            && min.y <= o.min.y && max.y >= o.max.y
            && min.z <= o.min.z && max.z >= o.max.z;
    }

    [[nodiscard]] bool contains(const Vec3& p) const noexcept {
        return p.x >= min.x && p.x <= max.x
            && p.y >= min.y && p.y <= max.y
            && p.z >= min.z && p.z <= max.z;
    }

    [[nodiscard]] Aabb3f transformed(const Transform& tf) const noexcept {
        const Vec3 c = tf.transformPoint(center());
        const Vec3 e = extents();
        const Mat3 r = tf.rotation.toMat3();
        const Vec3 worldE{
            math::abs(r.c0.x) * e.x + math::abs(r.c1.x) * e.y + math::abs(r.c2.x) * e.z,
            math::abs(r.c0.y) * e.x + math::abs(r.c1.y) * e.y + math::abs(r.c2.y) * e.z,
            math::abs(r.c0.z) * e.x + math::abs(r.c1.z) * e.y + math::abs(r.c2.z) * e.z,
        };
        return fromCenterExtents(c, worldE);
    }

    [[nodiscard]] bool intersectRay(const Vec3& origin, const Vec3& invDir, float maxT, float& outTMin) const noexcept {
        const float tx1 = (min.x - origin.x) * invDir.x;
        const float tx2 = (max.x - origin.x) * invDir.x;
        float tmin = math::min(tx1, tx2);
        float tmax = math::max(tx1, tx2);

        const float ty1 = (min.y - origin.y) * invDir.y;
        const float ty2 = (max.y - origin.y) * invDir.y;
        tmin = math::max(tmin, math::min(ty1, ty2));
        tmax = math::min(tmax, math::max(ty1, ty2));

        const float tz1 = (min.z - origin.z) * invDir.z;
        const float tz2 = (max.z - origin.z) * invDir.z;
        tmin = math::max(tmin, math::min(tz1, tz2));
        tmax = math::min(tmax, math::max(tz1, tz2));

        if (tmax >= math::max(0.0f, tmin) && tmin <= maxT) {
            outTMin = math::max(0.0f, tmin);
            return true;
        }
        return false;
    }

    [[nodiscard]] static Aabb3f merge(const Aabb3f& a, const Aabb3f& b) noexcept {
        return {minVec(a.min, b.min), maxVec(a.max, b.max)};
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

    [[nodiscard]] static constexpr Aabb3d fromCenterExtents(const Vec3d& center, const Vec3d& halfExtents) noexcept {
        return {center - halfExtents, center + halfExtents};
    }

    [[nodiscard]] bool isValid() const noexcept {
        return min.x <= max.x && min.y <= max.y && min.z <= max.z;
    }

    void expand(const Vec3d& p) noexcept {
        min.x = math::min(min.x, p.x);
        min.y = math::min(min.y, p.y);
        min.z = math::min(min.z, p.z);
        max.x = math::max(max.x, p.x);
        max.y = math::max(max.y, p.y);
        max.z = math::max(max.z, p.z);
    }

    void expand(const Aabb3d& other) noexcept {
        expand(other.min);
        expand(other.max);
    }

    [[nodiscard]] Aabb3d expanded(double margin) const noexcept {
        const Vec3d m{margin, margin, margin};
        return {min - m, max + m};
    }

    [[nodiscard]] Vec3d center() const noexcept {
        return (min + max) * 0.5;
    }

    [[nodiscard]] Vec3d extents() const noexcept {
        return (max - min) * 0.5;
    }

    [[nodiscard]] double surfaceArea() const noexcept {
        const Vec3d d = max - min;
        if (d.x < 0.0 || d.y < 0.0 || d.z < 0.0) {
            return 0.0;
        }
        return 2.0 * (d.x * d.y + d.y * d.z + d.z * d.x);
    }

    [[nodiscard]] bool overlaps(const Aabb3d& o) const noexcept {
        return min.x <= o.max.x && max.x >= o.min.x
            && min.y <= o.max.y && max.y >= o.min.y
            && min.z <= o.max.z && max.z >= o.min.z;
    }

    [[nodiscard]] bool contains(const Aabb3d& o) const noexcept {
        return min.x <= o.min.x && max.x >= o.max.x
            && min.y <= o.min.y && max.y >= o.max.y
            && min.z <= o.min.z && max.z >= o.max.z;
    }

    [[nodiscard]] bool contains(const Vec3d& p) const noexcept {
        return p.x >= min.x && p.x <= max.x
            && p.y >= min.y && p.y <= max.y
            && p.z >= min.z && p.z <= max.z;
    }

    [[nodiscard]] bool intersectRay(const Vec3d& origin, const Vec3d& invDir, double maxT, double& outTMin) const noexcept {
        const double tx1 = (min.x - origin.x) * invDir.x;
        const double tx2 = (max.x - origin.x) * invDir.x;
        double tmin = math::min(tx1, tx2);
        double tmax = math::max(tx1, tx2);

        const double ty1 = (min.y - origin.y) * invDir.y;
        const double ty2 = (max.y - origin.y) * invDir.y;
        tmin = math::max(tmin, math::min(ty1, ty2));
        tmax = math::min(tmax, math::max(ty1, ty2));

        const double tz1 = (min.z - origin.z) * invDir.z;
        const double tz2 = (max.z - origin.z) * invDir.z;
        tmin = math::max(tmin, math::min(tz1, tz2));
        tmax = math::min(tmax, math::max(tz1, tz2));

        if (tmax >= math::max(0.0, tmin) && tmin <= maxT) {
            outTMin = math::max(0.0, tmin);
            return true;
        }
        return false;
    }

    [[nodiscard]] static Aabb3d merge(const Aabb3d& a, const Aabb3d& b) noexcept {
        Aabb3d r = a;
        r.expand(b);
        return r;
    }
};

} // namespace cyphys

#include "cyphys/math/FpStrictEnd.h"
