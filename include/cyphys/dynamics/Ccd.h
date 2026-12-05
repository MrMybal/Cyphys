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
    cyskalyr::DVec3 impactPoint = cyskalyr::DVec3::zero();
    cyskalyr::Vec3 impactNormal = cyskalyr::Vec3::unitZ();
};

/// Optional pair predicate (e.g. PhysicsWorld::isCollisionExcluded): returns true when contacts between the two
/// bodies are disabled, in which case CCD ignores hits on that body.
using CcdPairExclusionFn = bool (*)(const void* user, BodyId a, BodyId b);

struct CcdSettings {
    /// Minimum motion relative to body min-extent before triggering TOI sweep.
    float motionThresholdFraction = 0.5f;
    /// Maximum number of successive TOI sweeps per body and step: after an impact the remaining motion (with the
    /// post-impact velocity) is swept again, so a body bouncing in a corridor cannot tunnel through the second wall.
    uint32_t maxToiIterations = 16;
    /// Small skin backoff at impact so discrete narrow-phase takes over cleanly next frame.
    float impactSkin = 0.2f; // cm
    CcdPairExclusionFn isPairExcluded = nullptr;
    const void* pairExclusionUser = nullptr;
};

/// Continuous Collision Detection (Speculative + Linear TOI Cast) preventing high-speed tunneling.
///
/// Hits at fraction 0 (cast shape already overlapping a target, e.g. a ball rolling on the ground) are left to the
/// discrete solver; in that case a ray cast from the center of mass still protects against tunneling through
/// obstacles ahead. Triggers, non-blocking responses and excluded pairs are ignored. A TOI is only enforced when the
/// discrete step would penetrate deeper than half the body's inner extent (shallow impacts are handled by the
/// speculative contacts of the solver).
class CcdSystem {
public:
    /// Performs linear TOI sweeps for all fast CCD-enabled dynamic bodies over dt.
    /// Clamps body motion to first TOI and resolves elastic/frictional impact impulses.
    ///
    /// `candidates`, when given, lists in increasing order the slots worth looking at (the awake bodies, see
    /// BodyStorage::collectMoving) so that sleeping bodies cost nothing; the result is the same as without it,
    /// a body woken by an impact being visited in its turn too. `woken` receives the slots of the sleeping
    /// bodies an impact woke.
    void resolveFastBodies(
        BodyStorage& bodies,
        const SceneQueries& queries,
        float dt,
        const CcdSettings& settings,
        std::vector<CcdImpact>* outImpacts = nullptr,
        const std::vector<uint32_t>* candidates = nullptr,
        std::vector<uint32_t>* woken = nullptr) const;
};

} // namespace cyphys
