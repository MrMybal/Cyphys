#include "cyphys/collision/Primitives.h"
#include "collision/RayTriangle.h"

#include <cmath>

namespace cyphys {

float rayTriangleTolerance(
    const cyskalyr::Vec3& tvec,
    const cyskalyr::Vec3& e1,
    const cyskalyr::Vec3& e2,
    float invDet) noexcept {
    const float reach = cyskalyr::abs(tvec.x) + cyskalyr::abs(tvec.y) + cyskalyr::abs(tvec.z);
    const float edges = cyskalyr::abs(e1.x) + cyskalyr::abs(e1.y) + cyskalyr::abs(e1.z)
        + cyskalyr::abs(e2.x) + cyskalyr::abs(e2.y) + cyskalyr::abs(e2.z);
    return (cyskalyr::min)(1e-6f + 2.5e-7f * reach * edges * cyskalyr::abs(invDet), kMaxRayTriangleTolerance);
}

namespace {

/// Where a ray enters a sphere at the origin (or a circle, for a ray without Z). The usual b * b - a * c takes the
/// square of the radius from the square of the distance: from 200 m, a radius of 12 cm is under its rounding. Here the
/// ray is first brought to its point closest to the centre, whose distance is compared to the radius.
struct RoundEntry {
    float t;                ///< along dir
    cyskalyr::Vec3 point;   ///< on the sphere
};

bool enterRound(const cyskalyr::Vec3& origin, const cyskalyr::Vec3& dir, float radius, RoundEntry& out) noexcept {
    const float a = cyskalyr::dot(dir, dir);
    if (a <= 1e-12f) {
        return false;
    }
    const float tClosest = -cyskalyr::dot(origin, dir) / a;
    const cyskalyr::Vec3 closest = origin + dir * tClosest;
    const float under = radius * radius - cyskalyr::dot(closest, closest);
    if (under < 0.0f) {
        return false;
    }
    const float half = cyskalyr::sqrt(under / a);
    out.t = tClosest - half;
    out.point = closest - dir * half;
    return true;
}

} // namespace

MassProperties SphereShape::computeMassProperties(float density) const noexcept {
    const float r = radius_;
    const float vol = (4.0f / 3.0f) * cyskalyr::kPi * r * r * r;
    const float mass = (cyskalyr::max)(vol * density, 1e-6f);
    return MassProperties{mass, vol, cyskalyr::Vec3::zero(), InertiaTensor::sphere(mass, r)};
}

bool SphereShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    RoundEntry entry{};
    if (!enterRound(origin, dir, radius_, entry)) {
        return false;
    }
    if (entry.t < 0.0f) {
        if (cyskalyr::dot(origin, origin) > radius_ * radius_) {
            return false;
        }
        entry = {0.0f, origin};
    }
    if (entry.t > maxT) {
        return false;
    }
    outHit.t = entry.t;
    outHit.normal = cyskalyr::normalizeOr(entry.point, cyskalyr::normalizeOr(-dir, cyskalyr::Vec3::unitZ(), 1e-6f), 1e-6f);
    outHit.subIndex = 0;
    outHit.materialSlotId = 0;
    return true;
}

MassProperties BoxShape::computeMassProperties(float density) const noexcept {
    const float vol = 8.0f * halfExtents_.x * halfExtents_.y * halfExtents_.z;
    const float mass = (cyskalyr::max)(vol * density, 1e-6f);
    return MassProperties{mass, vol, cyskalyr::Vec3::zero(), InertiaTensor::box(mass, halfExtents_)};
}

bool BoxShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    float tmin = 0.0f;
    float tmax = maxT;
    int hitAxis = -1;
    float hitSign = 1.0f;

    for (int axis = 0; axis < 3; ++axis) {
        const float o = origin[axis];
        const float d = dir[axis];
        const float he = halfExtents_[axis];
        if (cyskalyr::abs(d) <= 1e-12f) {
            if (o < -he || o > he) {
                return false;
            }
        } else {
            const float invD = 1.0f / d;
            float t1 = (-he - o) * invD;
            float t2 = (he - o) * invD;
            float sign = -1.0f;
            if (t1 > t2) {
                const float tmp = t1;
                t1 = t2;
                t2 = tmp;
                sign = 1.0f;
            }
            if (t1 > tmin) {
                tmin = t1;
                hitAxis = axis;
                hitSign = sign;
            }
            if (t2 < tmax) {
                tmax = t2;
            }
            if (tmin > tmax) {
                return false;
            }
        }
    }

    if (tmin < 0.0f || tmin > maxT) {
        return false;
    }

    outHit.t = tmin;
    cyskalyr::Vec3 n = cyskalyr::Vec3::zero();
    if (hitAxis >= 0) {
        n[hitAxis] = hitSign;
    } else {
        n = cyskalyr::normalizeOr(-dir, cyskalyr::Vec3::unitZ(), 1e-6f);
    }
    outHit.normal = n;
    outHit.subIndex = 0;
    outHit.materialSlotId = 0;
    return true;
}

MassProperties CapsuleShape::computeMassProperties(float density) const noexcept {
    const float r = radius_;
    const float h = 2.0f * halfHeight_;
    const float vol = cyskalyr::kPi * r * r * h + (4.0f / 3.0f) * cyskalyr::kPi * r * r * r;
    const float mass = (cyskalyr::max)(vol * density, 1e-6f);
    return MassProperties{mass, vol, cyskalyr::Vec3::zero(), InertiaTensor::capsuleZ(mass, r, halfHeight_)};
}

bool CapsuleShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    // Check if origin starts inside capsule
    {
        const float clampedZ = cyskalyr::clamp(origin.z, -halfHeight_, halfHeight_);
        const cyskalyr::Vec3 delta = origin - cyskalyr::Vec3{0.0f, 0.0f, clampedZ};
        if (cyskalyr::lengthSquared(delta) <= radius_ * radius_) {
            outHit.t = 0.0f;
            outHit.normal = cyskalyr::normalizeOr(delta, cyskalyr::normalizeOr(-dir, cyskalyr::Vec3::unitZ(), 1e-6f), 1e-6f);
            outHit.subIndex = 0;
            return true;
        }
    }

    bool hit = false;
    float bestT = maxT;
    cyskalyr::Vec3 bestNormal = cyskalyr::Vec3::unitZ();

    // 1. Infinite cylinder along Z, clamped to [-halfHeight_, +halfHeight_]
    RoundEntry side{};
    if (enterRound({origin.x, origin.y, 0.0f}, {dir.x, dir.y, 0.0f}, radius_, side) && side.t >= 0.0f && side.t <= bestT) {
        const float z = origin.z + dir.z * side.t;
        if (z >= -halfHeight_ && z <= halfHeight_) {
            bestT = side.t;
            bestNormal = cyskalyr::normalizeOr(side.point, cyskalyr::Vec3::unitY(), 1e-6f);
            hit = true;
        }
    }

    // 2. Top & bottom spherical caps
    for (const float cz : {halfHeight_, -halfHeight_}) {
        RoundEntry entry{};
        if (enterRound(origin - cyskalyr::Vec3{0.0f, 0.0f, cz}, dir, radius_, entry) && entry.t >= 0.0f && entry.t <= bestT) {
            bestT = entry.t;
            bestNormal = cyskalyr::normalizeOr(entry.point, cyskalyr::Vec3::unitZ(), 1e-6f);
            hit = true;
        }
    }

    if (hit) {
        outHit.t = bestT;
        outHit.normal = bestNormal;
        outHit.subIndex = 0;
        outHit.materialSlotId = 0;
    }
    return hit;
}

MassProperties CylinderShape::computeMassProperties(float density) const noexcept {
    const float vol = cyskalyr::kPi * radius_ * radius_ * (2.0f * halfHeight_);
    const float mass = (cyskalyr::max)(vol * density, 1e-6f);
    return MassProperties{mass, vol, cyskalyr::Vec3::zero(), InertiaTensor::cylinderZ(mass, radius_, halfHeight_)};
}

bool CylinderShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    if (cyskalyr::abs(origin.z) <= halfHeight_ && (origin.y * origin.y + origin.x * origin.x) <= radius_ * radius_) {
        outHit.t = 0.0f;
        outHit.normal = cyskalyr::normalizeOr(-dir, cyskalyr::Vec3::unitZ(), 1e-6f);
        outHit.subIndex = 0;
        return true;
    }

    bool hit = false;
    float bestT = maxT;
    cyskalyr::Vec3 bestNormal = cyskalyr::Vec3::unitZ();

    // Side cylinder
    RoundEntry side{};
    if (enterRound({origin.x, origin.y, 0.0f}, {dir.x, dir.y, 0.0f}, radius_, side) && side.t >= 0.0f && side.t <= bestT) {
        const float z = origin.z + dir.z * side.t;
        if (z >= -halfHeight_ && z <= halfHeight_) {
            bestT = side.t;
            bestNormal = cyskalyr::normalizeOr(side.point, cyskalyr::Vec3::unitY(), 1e-6f);
            hit = true;
        }
    }

    // Flat circular caps at +/- halfHeight_
    if (cyskalyr::abs(dir.z) > 1e-12f) {
        const float capZs[2] = {halfHeight_, -halfHeight_};
        const float capSigns[2] = {1.0f, -1.0f};
        for (int i = 0; i < 2; ++i) {
            const float t = (capZs[i] - origin.z) / dir.z;
            if (t >= 0.0f && t <= bestT) {
                const float y = origin.y + dir.y * t;
                const float x = origin.x + dir.x * t;
                if (y * y + x * x <= radius_ * radius_) {
                    bestT = t;
                    bestNormal = cyskalyr::Vec3{0.0f, 0.0f, capSigns[i]};
                    hit = true;
                }
            }
        }
    }

    if (hit) {
        outHit.t = bestT;
        outHit.normal = bestNormal;
        outHit.subIndex = 0;
        outHit.materialSlotId = 0;
    }
    return hit;
}

} // namespace cyphys
