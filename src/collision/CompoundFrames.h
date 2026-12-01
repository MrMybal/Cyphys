#pragma once

#include <cyskalyr/linear/Quat.h>
#include <cyskalyr/linear/RigidTransform.h>

namespace cyphys {

/// The pose of a compound's child: parent * child, with its rotation brought back to unit length
/// (CySkalyr's product does not renormalise). Contacts and query hits of the child start from it, and
/// the solver carries contacts from one step to the next. A degenerate child rotation gives the identity.
[[nodiscard]] inline cyskalyr::RigidTransform childPose(const cyskalyr::RigidTransform& parent,
                                                       const cyskalyr::RigidTransform& child) noexcept {
    const cyskalyr::RigidTransform pose = parent * child;
    return {pose.translation, cyskalyr::normalizeOr(pose.rotation, cyskalyr::Quat::identity(), 1e-6f)};
}

} // namespace cyphys
