#include "cyphys/collision/Primitives.h"

#include <cmath>
#include "math/DeterminismMath.h"

namespace cyphys {

MassProperties SphereShape::computeMassProperties(float density) const noexcept {
    const float r = radius_;
    const float vol = (4.0f / 3.0f) * cyskalyr::kPi * r * r * r;
    const float mass = (cyskalyr::max)(vol * density, math::kEpsilon);
    return MassProperties{mass, vol, cyskalyr::Vec3::zero(), InertiaTensor::sphere(mass, r)};
}

bool SphereShape::raycastLocal(
    const cyskalyr::Vec3& origin,
    const cyskalyr::Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    const float a = cyskalyr::dot(dir, dir);
    if (a <= math::kSmallEpsilon) {
        return false;
    }
    const float b = cyskalyr::dot(origin, dir);
    const float c = cyskalyr::dot(origin, origin) - radius_ * radius_;
    const float disc = b * b - a * c;
    if (disc < 0.0f) {
        return false;
    }
    const float sqrtDisc = cyskalyr::sqrt(disc);
    float t = (-b - sqrtDisc) / a;
    if (t < 0.0f) {
        if (c <= 0.0f) {
            t = 0.0f;
        } else {
            return false;
        }
    }
    if (t > maxT) {
        return false;
    }
    const cyskalyr::Vec3 p = origin + dir * t;
    outHit.t = t;
    outHit.normal = cyskalyr::normalizeOr(p, cyskalyr::normalizeOr(-dir, cyskalyr::Vec3::unitZ(), 1e-6f), 1e-6f);
    outHit.subIndex = 0;
    outHit.materialSlotId = 0;
    return true;
}

MassProperties BoxShape::computeMassProperties(float density) const noexcept {
    const float vol = 8.0f * halfExtents_.x * halfExtents_.y * halfExtents_.z;
    const float mass = (cyskalyr::max)(vol * density, math::kEpsilon);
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
        if (cyskalyr::abs(d) <= math::kSmallEpsilon) {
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
    const float mass = (cyskalyr::max)(vol * density, math::kEpsilon);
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
    const float a = dir.y * dir.y + dir.x * dir.x;
    const float b = origin.y * dir.y + origin.x * dir.x;
    const float c = origin.y * origin.y + origin.x * origin.x - radius_ * radius_;
    if (a > math::kSmallEpsilon) {
        const float disc = b * b - a * c;
        if (disc >= 0.0f) {
            const float t = (-b - cyskalyr::sqrt(disc)) / a;
            if (t >= 0.0f && t <= bestT) {
                const float z = origin.z + dir.z * t;
                if (z >= -halfHeight_ && z <= halfHeight_) {
                    bestT = t;
                    const cyskalyr::Vec3 p = origin + dir * t;
                    bestNormal = cyskalyr::normalizeOr(cyskalyr::Vec3{p.x, p.y, 0.0f}, cyskalyr::Vec3::unitY(), 1e-6f);
                    hit = true;
                }
            }
        }
    }

    // 2. Top & bottom spherical caps
    const float capZs[2] = {halfHeight_, -halfHeight_};
    const float dDotD = cyskalyr::dot(dir, dir);
    if (dDotD > math::kSmallEpsilon) {
        for (float cz : capZs) {
            const cyskalyr::Vec3 oc = origin - cyskalyr::Vec3{0.0f, 0.0f, cz};
            const float sb = cyskalyr::dot(oc, dir);
            const float sc = cyskalyr::dot(oc, oc) - radius_ * radius_;
            const float disc = sb * sb - dDotD * sc;
            if (disc >= 0.0f) {
                const float t = (-sb - cyskalyr::sqrt(disc)) / dDotD;
                if (t >= 0.0f && t <= bestT) {
                    const cyskalyr::Vec3 p = origin + dir * t;
                    bestT = t;
                    bestNormal = cyskalyr::normalizeOr(p - cyskalyr::Vec3{0.0f, 0.0f, cz}, cyskalyr::Vec3::unitZ(), 1e-6f);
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

MassProperties CylinderShape::computeMassProperties(float density) const noexcept {
    const float vol = cyskalyr::kPi * radius_ * radius_ * (2.0f * halfHeight_);
    const float mass = (cyskalyr::max)(vol * density, math::kEpsilon);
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
    const float a = dir.y * dir.y + dir.x * dir.x;
    const float b = origin.y * dir.y + origin.x * dir.x;
    const float c = origin.y * origin.y + origin.x * origin.x - radius_ * radius_;
    if (a > math::kSmallEpsilon) {
        const float disc = b * b - a * c;
        if (disc >= 0.0f) {
            const float t = (-b - cyskalyr::sqrt(disc)) / a;
            if (t >= 0.0f && t <= bestT) {
                const float z = origin.z + dir.z * t;
                if (z >= -halfHeight_ && z <= halfHeight_) {
                    bestT = t;
                    const cyskalyr::Vec3 p = origin + dir * t;
                    bestNormal = cyskalyr::normalizeOr(cyskalyr::Vec3{p.x, p.y, 0.0f}, cyskalyr::Vec3::unitY(), 1e-6f);
                    hit = true;
                }
            }
        }
    }

    // Flat circular caps at +/- halfHeight_
    if (cyskalyr::abs(dir.z) > math::kSmallEpsilon) {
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
