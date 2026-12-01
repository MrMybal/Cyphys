#pragma once

#include "cyphys/collision/Shape.h"

namespace cyphys {

class SphereShape final : public Shape {
public:
    explicit SphereShape(float radius = 0.5f) noexcept
        : radius_(math::max(radius, 1e-4f)) {
        flags_ = ShapeFlag_SimpleCollision;
    }

    [[nodiscard]] float radius() const noexcept { return radius_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Sphere; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }
    [[nodiscard]] float convexMargin() const noexcept override { return radius_; }

    [[nodiscard]] Aabb3f localBounds() const noexcept override {
        return Aabb3f::fromCenterExtents(Vec3::zero(), {radius_, radius_, radius_});
    }

    [[nodiscard]] Vec3 support(const Vec3& dir) const noexcept override {
        const float lSq = dir.lengthSq();
        if (lSq <= math::kSmallEpsilon) {
            return {radius_, 0.0f, 0.0f};
        }
        return dir * (radius_ / cyskalyr::sqrt(lSq));
    }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const Vec3& origin,
        const Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    float radius_;
};

class BoxShape final : public Shape {
public:
    explicit BoxShape(const Vec3& halfExtents = {0.5f, 0.5f, 0.5f}) noexcept
        : halfExtents_{
              math::max(halfExtents.x, 1e-4f),
              math::max(halfExtents.y, 1e-4f),
              math::max(halfExtents.z, 1e-4f),
          } {
        flags_ = ShapeFlag_SimpleCollision;
    }

    [[nodiscard]] const Vec3& halfExtents() const noexcept { return halfExtents_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Box; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }

    [[nodiscard]] Aabb3f localBounds() const noexcept override {
        return Aabb3f::fromCenterExtents(Vec3::zero(), halfExtents_);
    }

    [[nodiscard]] Vec3 support(const Vec3& dir) const noexcept override {
        return {
            dir.x >= 0.0f ? halfExtents_.x : -halfExtents_.x,
            dir.y >= 0.0f ? halfExtents_.y : -halfExtents_.y,
            dir.z >= 0.0f ? halfExtents_.z : -halfExtents_.z,
        };
    }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const Vec3& origin,
        const Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    Vec3 halfExtents_;
};

/// Capsule aligned along the local Y axis: cylinder segment [-halfHeight, +halfHeight] + hemispherical caps.
class CapsuleShape final : public Shape {
public:
    CapsuleShape(float radius = 0.5f, float halfHeight = 0.5f) noexcept
        : radius_(math::max(radius, 1e-4f)), halfHeight_(math::max(halfHeight, 0.0f)) {
        flags_ = ShapeFlag_SimpleCollision;
    }

    [[nodiscard]] float radius() const noexcept { return radius_; }
    [[nodiscard]] float halfHeight() const noexcept { return halfHeight_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Capsule; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }
    [[nodiscard]] float convexMargin() const noexcept override { return radius_; }

    [[nodiscard]] Aabb3f localBounds() const noexcept override {
        return Aabb3f::fromCenterExtents(Vec3::zero(), {radius_, halfHeight_ + radius_, radius_});
    }

    [[nodiscard]] Vec3 support(const Vec3& dir) const noexcept override {
        const Vec3 capCenter{0.0f, dir.y >= 0.0f ? halfHeight_ : -halfHeight_, 0.0f};
        const float lSq = dir.lengthSq();
        if (lSq <= math::kSmallEpsilon) {
            return capCenter + Vec3{radius_, 0.0f, 0.0f};
        }
        return capCenter + dir * (radius_ / cyskalyr::sqrt(lSq));
    }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const Vec3& origin,
        const Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    float radius_;
    float halfHeight_;
};

/// Cylinder aligned along the local Y axis: [-halfHeight, +halfHeight] with circular caps of radius.
class CylinderShape final : public Shape {
public:
    CylinderShape(float radius = 0.5f, float halfHeight = 0.5f) noexcept
        : radius_(math::max(radius, 1e-4f)), halfHeight_(math::max(halfHeight, 1e-4f)) {
        flags_ = ShapeFlag_SimpleCollision;
    }

    [[nodiscard]] float radius() const noexcept { return radius_; }
    [[nodiscard]] float halfHeight() const noexcept { return halfHeight_; }

    [[nodiscard]] ShapeType type() const noexcept override { return ShapeType::Cylinder; }
    [[nodiscard]] bool isConvex() const noexcept override { return true; }

    [[nodiscard]] Aabb3f localBounds() const noexcept override {
        return Aabb3f::fromCenterExtents(Vec3::zero(), {radius_, halfHeight_, radius_});
    }

    [[nodiscard]] Vec3 support(const Vec3& dir) const noexcept override {
        const float y = dir.y >= 0.0f ? halfHeight_ : -halfHeight_;
        const float xzSq = dir.x * dir.x + dir.z * dir.z;
        if (xzSq <= math::kSmallEpsilon) {
            return {radius_, y, 0.0f};
        }
        const float inv = radius_ / cyskalyr::sqrt(xzSq);
        return {dir.x * inv, y, dir.z * inv};
    }

    [[nodiscard]] MassProperties computeMassProperties(float density) const noexcept override;

    [[nodiscard]] bool raycastLocal(
        const Vec3& origin,
        const Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const override;

private:
    float radius_;
    float halfHeight_;
};

} // namespace cyphys
