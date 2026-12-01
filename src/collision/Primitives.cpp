#include "cyphys/collision/Primitives.h"

#include <cmath>

namespace cyphys {

MassProperties SphereShape::computeMassProperties(float density) const noexcept {
    const float r = radius_;
    const float vol = (4.0f / 3.0f) * cyskalyr::kPi * r * r * r;
    const float mass = (cyskalyr::max)(vol * density, math::kEpsilon);
    return MassProperties{mass, vol, Vec3::zero(), InertiaTensor::sphere(mass, r)};
}

bool SphereShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    const float a = dir.dot(dir);
    if (a <= math::kSmallEpsilon) {
        return false;
    }
    const float b = origin.dot(dir);
    const float c = origin.dot(origin) - radius_ * radius_;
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
    const Vec3 p = origin + dir * t;
    outHit.t = t;
    outHit.normal = p.normalized((-dir).normalized(Vec3::unitY()));
    outHit.subIndex = 0;
    outHit.materialSlotId = 0;
    return true;
}

MassProperties BoxShape::computeMassProperties(float density) const noexcept {
    const float vol = 8.0f * halfExtents_.x * halfExtents_.y * halfExtents_.z;
    const float mass = (cyskalyr::max)(vol * density, math::kEpsilon);
    return MassProperties{mass, vol, Vec3::zero(), InertiaTensor::box(mass, halfExtents_)};
}

bool BoxShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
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
    Vec3 n = Vec3::zero();
    if (hitAxis >= 0) {
        n[hitAxis] = hitSign;
    } else {
        n = (-dir).normalized(Vec3::unitY());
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
    return MassProperties{mass, vol, Vec3::zero(), InertiaTensor::capsuleY(mass, r, halfHeight_)};
}

bool CapsuleShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    // Check if origin starts inside capsule
    {
        const float clampedY = cyskalyr::clamp(origin.y, -halfHeight_, halfHeight_);
        const Vec3 delta = origin - Vec3{0.0f, clampedY, 0.0f};
        if (delta.lengthSq() <= radius_ * radius_) {
            outHit.t = 0.0f;
            outHit.normal = delta.normalized((-dir).normalized(Vec3::unitY()));
            outHit.subIndex = 0;
            return true;
        }
    }

    bool hit = false;
    float bestT = maxT;
    Vec3 bestNormal = Vec3::unitY();

    // 1. Infinite cylinder along Y, clamped to [-halfHeight_, +halfHeight_]
    const float a = dir.x * dir.x + dir.z * dir.z;
    const float b = origin.x * dir.x + origin.z * dir.z;
    const float c = origin.x * origin.x + origin.z * origin.z - radius_ * radius_;
    if (a > math::kSmallEpsilon) {
        const float disc = b * b - a * c;
        if (disc >= 0.0f) {
            const float t = (-b - cyskalyr::sqrt(disc)) / a;
            if (t >= 0.0f && t <= bestT) {
                const float y = origin.y + dir.y * t;
                if (y >= -halfHeight_ && y <= halfHeight_) {
                    bestT = t;
                    const Vec3 p = origin + dir * t;
                    bestNormal = Vec3{p.x, 0.0f, p.z}.normalized(Vec3::unitX());
                    hit = true;
                }
            }
        }
    }

    // 2. Top & bottom spherical caps
    const float capYs[2] = {halfHeight_, -halfHeight_};
    const float dDotD = dir.dot(dir);
    if (dDotD > math::kSmallEpsilon) {
        for (float cy : capYs) {
            const Vec3 oc = origin - Vec3{0.0f, cy, 0.0f};
            const float sb = oc.dot(dir);
            const float sc = oc.dot(oc) - radius_ * radius_;
            const float disc = sb * sb - dDotD * sc;
            if (disc >= 0.0f) {
                const float t = (-sb - cyskalyr::sqrt(disc)) / dDotD;
                if (t >= 0.0f && t <= bestT) {
                    const Vec3 p = origin + dir * t;
                    bestT = t;
                    bestNormal = (p - Vec3{0.0f, cy, 0.0f}).normalized(Vec3::unitY());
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
    return MassProperties{mass, vol, Vec3::zero(), InertiaTensor::cylinderY(mass, radius_, halfHeight_)};
}

bool CylinderShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    if (cyskalyr::abs(origin.y) <= halfHeight_ && (origin.x * origin.x + origin.z * origin.z) <= radius_ * radius_) {
        outHit.t = 0.0f;
        outHit.normal = (-dir).normalized(Vec3::unitY());
        outHit.subIndex = 0;
        return true;
    }

    bool hit = false;
    float bestT = maxT;
    Vec3 bestNormal = Vec3::unitY();

    // Side cylinder
    const float a = dir.x * dir.x + dir.z * dir.z;
    const float b = origin.x * dir.x + origin.z * dir.z;
    const float c = origin.x * origin.x + origin.z * origin.z - radius_ * radius_;
    if (a > math::kSmallEpsilon) {
        const float disc = b * b - a * c;
        if (disc >= 0.0f) {
            const float t = (-b - cyskalyr::sqrt(disc)) / a;
            if (t >= 0.0f && t <= bestT) {
                const float y = origin.y + dir.y * t;
                if (y >= -halfHeight_ && y <= halfHeight_) {
                    bestT = t;
                    const Vec3 p = origin + dir * t;
                    bestNormal = Vec3{p.x, 0.0f, p.z}.normalized(Vec3::unitX());
                    hit = true;
                }
            }
        }
    }

    // Flat circular caps at +/- halfHeight_
    if (cyskalyr::abs(dir.y) > math::kSmallEpsilon) {
        const float capYs[2] = {halfHeight_, -halfHeight_};
        const float capSigns[2] = {1.0f, -1.0f};
        for (int i = 0; i < 2; ++i) {
            const float t = (capYs[i] - origin.y) / dir.y;
            if (t >= 0.0f && t <= bestT) {
                const float x = origin.x + dir.x * t;
                const float z = origin.z + dir.z * t;
                if (x * x + z * z <= radius_ * radius_) {
                    bestT = t;
                    bestNormal = Vec3{0.0f, capSigns[i], 0.0f};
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
