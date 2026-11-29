#pragma once

#include "cyphys/math/Bounds.h"

#include <cmath>
#include <cstdint>

#include "cyphys/math/FpStrictBegin.h"

namespace cyphys {

using WorldPos = Vec3d;

inline constexpr double kDefaultSectorSize = 4096.0;

/// Sector-based Large World Coordinate representation: int64 sector indices + double local offset.
struct SectorCoord {
    int64_t sx = 0;
    int64_t sy = 0;
    int64_t sz = 0;
    Vec3d local = Vec3d::zero();

    [[nodiscard]] static SectorCoord fromWorldPos(const WorldPos& p, double sectorSize = kDefaultSectorSize) noexcept {
        const int64_t ix = static_cast<int64_t>(std::floor(p.x / sectorSize));
        const int64_t iy = static_cast<int64_t>(std::floor(p.y / sectorSize));
        const int64_t iz = static_cast<int64_t>(std::floor(p.z / sectorSize));
        return SectorCoord{
            ix,
            iy,
            iz,
            {
                p.x - static_cast<double>(ix) * sectorSize,
                p.y - static_cast<double>(iy) * sectorSize,
                p.z - static_cast<double>(iz) * sectorSize,
            },
        };
    }

    [[nodiscard]] WorldPos toWorldPos(double sectorSize = kDefaultSectorSize) const noexcept {
        return WorldPos{
            static_cast<double>(sx) * sectorSize + local.x,
            static_cast<double>(sy) * sectorSize + local.y,
            static_cast<double>(sz) * sectorSize + local.z,
        };
    }

    /// Relative vector (other - this) preserving full sub-millimeter precision at astronomical distances.
    [[nodiscard]] Vec3d deltaTo(const SectorCoord& other, double sectorSize = kDefaultSectorSize) const noexcept {
        return Vec3d{
            static_cast<double>(other.sx - sx) * sectorSize + (other.local.x - local.x),
            static_cast<double>(other.sy - sy) * sectorSize + (other.local.y - local.y),
            static_cast<double>(other.sz - sz) * sectorSize + (other.local.z - local.z),
        };
    }
};

struct WorldTransform {
    WorldPos position = WorldPos::zero();
    Quat rotation = Quat::identity();

    [[nodiscard]] static constexpr WorldTransform identity() noexcept {
        return {WorldPos::zero(), Quat::identity()};
    }

    [[nodiscard]] WorldPos transformPoint(const Vec3& localPoint) const noexcept {
        const Vec3 r = rotation.rotate(localPoint);
        return {position.x + r.x, position.y + r.y, position.z + r.z};
    }

    [[nodiscard]] WorldPos transformPoint(const Vec3d& localPoint) const noexcept {
        const Mat3 m = rotation.toMat3();
        return {
            position.x + (m.c0.x * localPoint.x + m.c1.x * localPoint.y + m.c2.x * localPoint.z),
            position.y + (m.c0.y * localPoint.x + m.c1.y * localPoint.y + m.c2.y * localPoint.z),
            position.z + (m.c0.z * localPoint.x + m.c1.z * localPoint.y + m.c2.z * localPoint.z),
        };
    }

    [[nodiscard]] Vec3 inverseTransformPointFloat(const WorldPos& worldPoint) const noexcept {
        const Vec3d rel = worldPoint - position;
        return rotation.rotateInv(rel.toFloat());
    }

    [[nodiscard]] Vec3d inverseTransformPointDouble(const WorldPos& worldPoint) const noexcept {
        const Vec3d rel = worldPoint - position;
        const Mat3 m = rotation.toMat3().transposed();
        return {
            m.c0.x * rel.x + m.c1.x * rel.y + m.c2.x * rel.z,
            m.c0.y * rel.x + m.c1.y * rel.y + m.c2.y * rel.z,
            m.c0.z * rel.x + m.c1.z * rel.y + m.c2.z * rel.z,
        };
    }

    [[nodiscard]] Aabb3d transformAabb(const Aabb3f& localBounds) const noexcept {
        const Vec3 lc = localBounds.center();
        const Vec3 le = localBounds.extents();
        const WorldPos wc = transformPoint(lc);
        const Mat3 r = rotation.toMat3();
        const Vec3d we{
            static_cast<double>(math::abs(r.c0.x) * le.x + math::abs(r.c1.x) * le.y + math::abs(r.c2.x) * le.z),
            static_cast<double>(math::abs(r.c0.y) * le.x + math::abs(r.c1.y) * le.y + math::abs(r.c2.y) * le.z),
            static_cast<double>(math::abs(r.c0.z) * le.x + math::abs(r.c1.z) * le.y + math::abs(r.c2.z) * le.z),
        };
        return Aabb3d::fromCenterExtents(wc, we);
    }
};

/// Island-local float32 simulation frame centered at a double3 world origin.
/// Enables 100% float32 SIMD narrow-phase & TGS solving with sub-mm accuracy even at 10^8 km.
struct IslandFrame {
    WorldPos origin = WorldPos::zero();

    [[nodiscard]] Vec3 toLocal(const WorldPos& worldPos) const noexcept {
        return (worldPos - origin).toFloat();
    }

    [[nodiscard]] Transform toLocal(const WorldTransform& tf) const noexcept {
        return Transform{toLocal(tf.position), tf.rotation};
    }

    [[nodiscard]] WorldPos toWorld(const Vec3& localPos) const noexcept {
        return WorldPos{
            origin.x + static_cast<double>(localPos.x),
            origin.y + static_cast<double>(localPos.y),
            origin.z + static_cast<double>(localPos.z),
        };
    }

    [[nodiscard]] WorldTransform toWorld(const Transform& localTf) const noexcept {
        return WorldTransform{toWorld(localTf.position), localTf.rotation};
    }
};

} // namespace cyphys

#include "cyphys/math/FpStrictEnd.h"
