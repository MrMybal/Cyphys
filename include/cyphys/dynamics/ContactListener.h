#pragma once

#include "cyphys/core/Types.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

namespace cyphys {

struct ContactEvent {
    BodyId bodyA = BodyId::invalid();
    BodyId bodyB = BodyId::invalid();
    cyskalyr::DVec3 worldPoint = cyskalyr::DVec3::zero();
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    float normalImpulse = 0.0f;
    float approachSpeed = 0.0f;
    bool isTrigger = false;
};

/// Callback interface for gameplay, VFX, and CyDSP physical impact audio events.
class IContactListener {
public:
    virtual ~IContactListener() = default;

    virtual void onContactAdded(const ContactEvent& event) { (void)event; }
    virtual void onContactPersisted(const ContactEvent& event) { (void)event; }
    virtual void onContactRemoved(BodyId bodyA, BodyId bodyB) {
        (void)bodyA;
        (void)bodyB;
    }
};

} // namespace cyphys
