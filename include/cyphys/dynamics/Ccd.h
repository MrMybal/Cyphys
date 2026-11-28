#pragma once

#include "cyphys/collision/SceneQueries.h"
#include "cyphys/dynamics/BodyStorage.h"

#include <cstdint>
#include <vector>

namespace cyphys {

struct CcdImpact {
    BodyId movingBody = BodyId::invalid();
    BodyId hitBody = BodyId::invalid();
    float toi = 1.0f; // Time of impact in [0, 1]
    WorldPos impactPoint = WorldPos::zero();
    Vec3 impactNormal = Vec3::unitY();
};

struct CcdSettings {
    /// Minimum motion relative to body min-extent before triggering TOI sweep.
    float motionThresholdFraction = 0.5f;
    /// Maximum bisection / conservative-advancement iterations for linear + angular TOI.
    uint32_t maxToiIterations = 16;
    /// Small skin backoff at impact so discrete narrow-phase takes over cleanly next frame.
    float impactSkin = 0.002f;
};

/// Continuous Collision Detection (Speculative + Linear/Angular TOI Cast) preventing high-speed tunneling.
class CcdSystem {
public:
    /// Performs linear + angular TOI sweeps for all fast CCD-enabled dynamic bodies over dt.
    /// Clamps body motion to first TOI and resolves elastic/frictional impact impulses.
    void resolveFastBodies(
        BodyStorage& bodies,
        const SceneQueries& queries,
        float dt,
        const CcdSettings& settings,
        std::vector<CcdImpact>* outImpacts = nullptr) const;
};

} // namespace cyphys
