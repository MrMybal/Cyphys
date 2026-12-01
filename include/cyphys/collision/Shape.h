#pragma once

#include "cyphys/core/Cpu.h"
#include "cyphys/core/Units.h"
#include <cyskalyr/geom/Aabb.h>
#include <cyskalyr/linear/Vec3.h>

#include "cyphys/dynamics/InertiaTensor.h"

#include <cstdint>
#include <functional>

namespace cyphys {

enum class ShapeType : uint8_t {
    Sphere = 0,
    Box = 1,
    Capsule = 2,
    Cylinder = 3,
    ConvexHull = 4,
    Compound = 5,
    TriangleMesh = 6,
    HeightField = 7,
};

enum ShapeFlags : uint32_t {
    ShapeFlag_None = 0,
    ShapeFlag_SimpleCollision = 1u << 0,
    ShapeFlag_ComplexCollision = 1u << 1,
    ShapeFlag_VisibilityCollision = 1u << 2,
    ShapeFlag_Trigger = 1u << 3,
};

struct MassProperties {
    float mass = 1.0f;     // kg
    float volume = 1.0e6f; // cm^3
    cyskalyr::Vec3 centerOfMass = cyskalyr::Vec3::zero();
    InertiaTensor inertia = InertiaTensor::fromDiagonal({1.0f, 1.0f, 1.0f});
};

struct LocalRayHit {
    float t = 0.0f;
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    /// Leaf feature: triangle index (mesh / heightfield), face index (hull), 0 for primitives.
    uint32_t subIndex = 0;
    /// Index of the CompoundShape child that was hit (outermost compound), 0xFFFFFFFF when not a compound.
    uint32_t childIndex = 0xFFFFFFFFu;
    uint16_t materialSlotId = 0;
    float uvU = 0.0f;
    float uvV = 0.0f;
};

using LocalAlphaTestFn = std::function<bool(uint32_t triIndex, uint16_t materialSlotId, float u, float v)>;

class Shape {
public:
    virtual ~Shape() = default;

    [[nodiscard]] virtual ShapeType type() const noexcept = 0;
    [[nodiscard]] virtual uint32_t flags() const noexcept { return flags_; }
    void setFlags(uint32_t f) noexcept { flags_ = f; }

    [[nodiscard]] virtual bool isConvex() const noexcept = 0;
    [[nodiscard]] virtual cyskalyr::Aabb localBounds() const noexcept = 0;
    /// Collision margin of a convex shape, cm.
    [[nodiscard]] virtual float convexMargin() const noexcept { return 1.0f; }

    /// Support point in local space along direction dir (valid for convex shapes).
    [[nodiscard]] virtual cyskalyr::Vec3 support(const cyskalyr::Vec3& dir) const noexcept {
        (void)dir;
        return cyskalyr::Vec3::zero();
    }

    [[nodiscard]] virtual MassProperties computeMassProperties(float density) const noexcept = 0;

    [[nodiscard]] virtual bool raycastLocal(
        const cyskalyr::Vec3& origin,
        const cyskalyr::Vec3& dir,
        float maxT,
        LocalRayHit& outHit,
        CpuBackend simdBackend = CpuBackend::automatic,
        const LocalAlphaTestFn& alphaTest = {}) const = 0;

protected:
    uint32_t flags_ = ShapeFlag_SimpleCollision;
};

} // namespace cyphys
