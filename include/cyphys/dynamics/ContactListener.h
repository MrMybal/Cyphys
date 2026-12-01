#pragma once

#include "cyphys/core/Types.h"
#include "cyphys/math/Lwc.h"

namespace cyphys {

struct ContactEvent {
    BodyId bodyA = BodyId::invalid();
    BodyId bodyB = BodyId::invalid();
    WorldPos worldPoint = WorldPos::zero();
    Vec3 normal = Vec3::unitZ();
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
