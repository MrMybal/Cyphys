#pragma once

#include "cyphys/dynamics/BodyStorage.h"

#include <cyskalyr/CySkalyr.h>

namespace cyphys {

/// Where the centre of mass of a body is; its origin, unless the body is dynamic.
inline cyskalyr::DVec3 centerOfMass(const BodyStorage& bodies, uint32_t i) noexcept {
    return bodies.positionAt(i) + cyskalyr::DVec3(cyskalyr::rotate(bodies.rotationAt(i), bodies.localCom[i]));
}

/// The velocity of a point of a body, its rotation included: what touches a body there sees this, and not the velocity
/// of its centre.
inline cyskalyr::Vec3 velocityAt(const BodyStorage& bodies, uint32_t i, const cyskalyr::DVec3& point) noexcept {
    if (bodies.motionType[i] == MotionType::Static) return cyskalyr::Vec3::zero();
    const cyskalyr::Vec3 r = cyskalyr::Vec3(point - centerOfMass(bodies, i));
    return bodies.linearVelocityAt(i) + cyskalyr::cross(bodies.angularVelocityAt(i), r);
}

} // namespace cyphys
