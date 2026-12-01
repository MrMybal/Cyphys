#pragma once

#include "cyphys/math/Bounds.h"

#include <cyskalyr/lwc/Sectors.h>
#include <cyskalyr/lwc/WorldCoords.h>

#include <cstdint>

#include "cyphys/math/FpStrictBegin.h"

namespace cyphys {

using WorldPos = Vec3d;

/// Side of a sector, cm: CySkalyr's (65 536 cm = 655.36 m), the same for every Cyngine library.
inline constexpr double kDefaultSectorSize = cyskalyr::kDefaultSectorSize;

/// Sector-based Large World Coordinate representation: int64 sector indices + double local offset.
struct SectorCoord {
    int64_t sx = 0;
    int64_t sy = 0;
    int64_t sz = 0;
    Vec3d local = Vec3d::zero();

    /// The sector is cyskalyr::sectorOf (floor(p / size), lower faces included); the offset stays f64.
    [[nodiscard]] static SectorCoord fromWorldPos(const WorldPos& p, double sectorSize = kDefaultSectorSize) noexcept {
        const cyskalyr::SectorCoord s = cyskalyr::sectorOf(p.toSkalyr(), sectorSize);
        return SectorCoord{s.x, s.y, s.z,
                           p - Vec3d::fromSkalyr(cyskalyr::sectorOrigin(s, sectorSize))};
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

    /// Rotated in f32, offset in f64 (cyskalyr::toWorld).
    [[nodiscard]] WorldPos transformPoint(const Vec3& localPoint) const noexcept {
        return Vec3d::fromSkalyr(cyskalyr::toWorld(rotation.rotate(localPoint).toSkalyr(), position.toSkalyr()));
    }

    /// The whole computation in f64, with the f32 rotation.
    [[nodiscard]] WorldPos transformPoint(const Vec3d& localPoint) const noexcept {
        const cyskalyr::DMat3 m(rotation.toMat3().toSkalyr());
        return Vec3d::fromSkalyr(position.toSkalyr() + m * localPoint.toSkalyr());
    }

    [[nodiscard]] Vec3 inverseTransformPointFloat(const WorldPos& worldPoint) const noexcept {
        return rotation.rotateInv(Vec3::fromSkalyr(cyskalyr::toCameraRelative(worldPoint.toSkalyr(), position.toSkalyr())));
    }

    [[nodiscard]] Vec3d inverseTransformPointDouble(const WorldPos& worldPoint) const noexcept {
        const cyskalyr::DMat3 m(rotation.toMat3().transposed().toSkalyr());
        return Vec3d::fromSkalyr(m * (worldPoint - position).toSkalyr());
    }

    /// Conservative world bounds: the local box rotated in f32, then placed in f64.
    [[nodiscard]] Aabb3d transformAabb(const Aabb3f& localBounds) const noexcept {
        const Aabb3f rotated = localBounds.transformed(Transform{Vec3::zero(), rotation});
        const cyskalyr::DVec3 at = position.toSkalyr();
        return Aabb3d{Vec3d::fromSkalyr(cyskalyr::toWorld(rotated.min.toSkalyr(), at)),
                      Vec3d::fromSkalyr(cyskalyr::toWorld(rotated.max.toSkalyr(), at))};
    }
};

/// Island-local float32 simulation frame centered at a double3 world origin.
/// Enables 100% float32 SIMD narrow-phase & TGS solving with sub-mm accuracy even at 10^8 km.
struct IslandFrame {
    WorldPos origin = WorldPos::zero();

    [[nodiscard]] Vec3 toLocal(const WorldPos& worldPos) const noexcept {
        return Vec3::fromSkalyr(cyskalyr::toCameraRelative(worldPos.toSkalyr(), origin.toSkalyr()));
    }

    [[nodiscard]] Transform toLocal(const WorldTransform& tf) const noexcept {
        return Transform{toLocal(tf.position), tf.rotation};
    }

    [[nodiscard]] WorldPos toWorld(const Vec3& localPos) const noexcept {
        return Vec3d::fromSkalyr(cyskalyr::toWorld(localPos.toSkalyr(), origin.toSkalyr()));
    }

    [[nodiscard]] WorldTransform toWorld(const Transform& localTf) const noexcept {
        return WorldTransform{toWorld(localTf.position), localTf.rotation};
    }
};

} // namespace cyphys

#include "cyphys/math/FpStrictEnd.h"
