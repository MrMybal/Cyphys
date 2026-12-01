#pragma once

#include "cyphys/collision/Shape.h"

namespace cyphys {

class SphereShape final : public Shape {
public:
    /// Radius in cm (at least 1e-2 cm).
    explicit SphereShape(float radius = 50.0f) noexcept
        : radius_((cyskalyr::max)(radius, 1e-2f)) {
        flags_ = ShapeFlag_SimpleCollision;
    }

    [[nodiscard]] float radius() const noexcept { return radius_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Sphere; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }
    [[nodiscard]] float convexMargin() const noexcept override { return radius_; }

    [[nodiscard]] cyskalyr::Aabb localBounds() const noexcept override {
        return cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {radius_, radius_, radius_});
    }

    [[nodiscard]] cyskalyr::Vec3 support(const cyskalyr::Vec3& dir) const noexcept override {
        const float lSq = cyskalyr::lengthSquared(dir);
        if (lSq <= 1e-12f) {
            return {0.0f, radius_, 0.0f};
        }
        return dir * (radius_ / cyskalyr::sqrt(lSq));
    }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    float radius_;
};

class BoxShape final : public Shape {
public:
    /// Half extents in cm (each at least 1e-2 cm).
    explicit BoxShape(const cyskalyr::Vec3& halfExtents = {50.0f, 50.0f, 50.0f}) noexcept
        : halfExtents_{
              (cyskalyr::max)(halfExtents.x, 1e-2f),
              (cyskalyr::max)(halfExtents.y, 1e-2f),
              (cyskalyr::max)(halfExtents.z, 1e-2f),
          } {
        flags_ = ShapeFlag_SimpleCollision;
    }

    [[nodiscard]] const cyskalyr::Vec3& halfExtents() const noexcept { return halfExtents_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Box; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }

    [[nodiscard]] cyskalyr::Aabb localBounds() const noexcept override {
        return cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), halfExtents_);
    }

    [[nodiscard]] cyskalyr::Vec3 support(const cyskalyr::Vec3& dir) const noexcept override {
        return {
            dir.x >= 0.0f ? halfExtents_.x : -halfExtents_.x,
            dir.y >= 0.0f ? halfExtents_.y : -halfExtents_.y,
            dir.z >= 0.0f ? halfExtents_.z : -halfExtents_.z,
        };
    }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    cyskalyr::Vec3 halfExtents_{};
};

/// Capsule aligned along the local Z axis (up): cylinder segment [-halfHeight, +halfHeight] + hemispherical
/// caps. Radius and half height in cm.
class CapsuleShape final : public Shape {
public:
    CapsuleShape(float radius = 50.0f, float halfHeight = 50.0f) noexcept
        : radius_((cyskalyr::max)(radius, 1e-2f)), halfHeight_((cyskalyr::max)(halfHeight, 0.0f)) {
        flags_ = ShapeFlag_SimpleCollision;
    }

    [[nodiscard]] float radius() const noexcept { return radius_; }
    [[nodiscard]] float halfHeight() const noexcept { return halfHeight_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Capsule; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }
    [[nodiscard]] float convexMargin() const noexcept override { return radius_; }

    [[nodiscard]] cyskalyr::Aabb localBounds() const noexcept override {
        return cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {radius_, radius_, halfHeight_ + radius_});
    }

    [[nodiscard]] cyskalyr::Vec3 support(const cyskalyr::Vec3& dir) const noexcept override {
        const cyskalyr::Vec3 capCenter{0.0f, 0.0f, dir.z >= 0.0f ? halfHeight_ : -halfHeight_};
        const float lSq = cyskalyr::lengthSquared(dir);
        if (lSq <= 1e-12f) {
            return capCenter + cyskalyr::Vec3{0.0f, radius_, 0.0f};
        }
        return capCenter + dir * (radius_ / cyskalyr::sqrt(lSq));
    }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    float radius_;
    float halfHeight_;
};

/// Cylinder aligned along the local Z axis (up): [-halfHeight, +halfHeight] with circular caps of radius.
/// Radius and half height in cm.
class CylinderShape final : public Shape {
public:
    CylinderShape(float radius = 50.0f, float halfHeight = 50.0f) noexcept
        : radius_((cyskalyr::max)(radius, 1e-2f)), halfHeight_((cyskalyr::max)(halfHeight, 1e-2f)) {
        flags_ = ShapeFlag_SimpleCollision;
    }

    [[nodiscard]] float radius() const noexcept { return radius_; }
    [[nodiscard]] float halfHeight() const noexcept { return halfHeight_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Cylinder; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }

    [[nodiscard]] cyskalyr::Aabb localBounds() const noexcept override {
        return cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {radius_, radius_, halfHeight_});
    }

    [[nodiscard]] cyskalyr::Vec3 support(const cyskalyr::Vec3& dir) const noexcept override {
        const float z = dir.z >= 0.0f ? halfHeight_ : -halfHeight_;
        const float xySq = dir.y * dir.y + dir.x * dir.x;
        if (xySq <= 1e-12f) {
            return {0.0f, radius_, z};
        }
        const float inv = radius_ / cyskalyr::sqrt(xySq);
        return {dir.x * inv, dir.y * inv, z};
    }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    float radius_;
    float halfHeight_;
};

} // namespace cyphys
