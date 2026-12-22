#pragma once

#include "cyphys/collision/Channels.h"
#include "cyphys/collision/Shape.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <cstdint>
#include <memory>

namespace cyphys {

enum class MotionType : uint8_t {
    Static = 0,
    Kinematic = 1,
    Dynamic = 2,
};

struct PhysicsMaterial {
    float friction = 0.5f;
    float restitution = 0.0f;
    float restitutionThreshold = 100.0f; // cm/s: slower impacts do not bounce
    /// kg/cm^3 (water: 1e-3). The default, 1e-6 kg/cm^3, is 1 kg/m^3.
    float density = 1.0e-6f;

    static constexpr bool kPlainState = true; // no padding: see SavedState
};

struct BodyDesc {
    MotionType motionType = MotionType::Dynamic;
    cyskalyr::WorldRigidTransform transform = cyskalyr::WorldRigidTransform::identity();
    cyskalyr::Vec3 linearVelocity = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 angularVelocity = cyskalyr::Vec3::zero();
    std::shared_ptr<const Shape> shape;
    std::shared_ptr<const Shape> complexShape;
    std::shared_ptr<const Shape> visibilityShape;
    PhysicsMaterial material{};
    CollisionFilter filter{CollisionChannel::WorldDynamic, kAllChannelsMask, kNoChannelsMask};
    /// If > 0, overrides mass computed from shape volume * density.
    float massOverride = 0.0f;
    float linearDamping = 0.01f;
    float angularDamping = 0.02f;
    float gravityFactor = 1.0f;
    bool allowSleep = true;
    bool enableCcd = false;
    bool isTrigger = false;
    uint64_t userData = 0;
};

} // namespace cyphys
