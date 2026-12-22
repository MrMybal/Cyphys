#include <CyInsightLib/Macros.hpp>
#include "cyphys/dynamics/Ccd.h"
#include "dynamics/PointVelocity.h"
#include "core/Timestep.h"

#include <cmath>
#include <optional>

namespace cyphys {

namespace {

/// Cast distance below which a shape-cast hit is treated as an initial overlap (left to the discrete solver).
constexpr float kInitialOverlapDistance = 1e-2f; // cm

struct CcdIgnoreContext {
    const BodyStorage* bodies = nullptr;
    const CcdSettings* settings = nullptr;
    BodyId self = BodyId::invalid();
};

/// Rejected inside the query itself, so the cast returns the first body that can actually stop the CCD body:
/// a trigger, a non-blocking body or an excluded pair (e.g. the joint partner) in front of a wall must not
/// hide the wall.
bool ccdIgnoreBody(const void* user, BodyId id) {
    const auto& ctx = *static_cast<const CcdIgnoreContext*>(user);
    const BodyStorage& bodies = *ctx.bodies;
    if (!bodies.isValid(id)) return false;
    const uint32_t idx = id.index;
    if (bodies.isTrigger[idx] != 0) return true;
    if (CollisionFilter::evaluatePair(bodies.filters[ctx.self.index], bodies.filters[idx]) != CollisionResponse::Block) {
        return true;
    }
    return ctx.settings->isPairExcluded != nullptr
        && ctx.settings->isPairExcluded(ctx.settings->pairExclusionUser, ctx.self, id);
}

} // namespace

void CcdSystem::resolveFastBodies(
    BodyStorage& bodies,
    const SceneQueries& queries,
    float dt,
    const CcdSettings& settings,
    std::vector<CcdImpact>* outImpacts,
    const std::vector<uint32_t>* candidates,
    std::vector<uint32_t>* woken) const {
    CYI_SCOPE("Cyphys/World/CCD");
    if (!isTimestep(dt)) {
        return;
    }

    const uint32_t n = bodies.slotCount();
    const uint32_t maxIterations = (settings.maxToiIterations > 0u) ? settings.maxToiIterations : 1u;
    // Even an empty vector allocates an iterator proxy in MSVC Debug. Construct the fallback
    // only when the caller did not provide its reusable scratch list.
    std::optional<std::vector<uint32_t>> wokenHere;
    if (woken == nullptr) wokenHere.emplace();
    std::vector<uint32_t>& wokenSlots = woken != nullptr ? *woken : *wokenHere;
    const size_t firstWoken = wokenSlots.size();
    const auto resolveBody = [&](uint32_t i) {
        if (!bodies.alive[i] || bodies.motionType[i] != MotionType::Dynamic) return;
        if (bodies.sleeping[i] || !bodies.ccdEnabled[i] || !bodies.shapes[i] || bodies.isTrigger[i]) return;

        const cyskalyr::Vec3 angVel = bodies.angularVelocityAt(i);
        const cyskalyr::Aabb localBox = bodies.shapes[i]->localBounds();
        const cyskalyr::Vec3 ext = localBox.extents();
        const float minExt = (cyskalyr::max)((cyskalyr::min)(ext.x, (cyskalyr::min)(ext.y, ext.z)), 1e-1f); // cm
        const float maxRadius = cyskalyr::length(ext);

        {
            const float dispLen0 = cyskalyr::length(bodies.linearVelocityAt(i)) * dt;
            const float angDisp = cyskalyr::length(angVel) * maxRadius * dt;
            // Trigger CCD when linear + angular sweep exceeds fraction of inner radius
            if (dispLen0 + angDisp <= minExt * settings.motionThresholdFraction || dispLen0 <= 1e-10f) { // cm
                return;
            }
        }

        const BodyId id = bodies.idAt(i);
        QueryFilter qf{};
        qf.complexity = QueryComplexity::Contact;
        qf.filter = bodies.filters[i];
        qf.ignoreBody = id;
        const CcdIgnoreContext ignoreCtx{&bodies, &settings, id};
        qf.ignoreFn = &ccdIgnoreBody;
        qf.ignoreUser = &ignoreCtx;

        for (uint32_t iter = 0; iter < maxIterations; ++iter) {
            const cyskalyr::Vec3 vel = bodies.linearVelocityAt(i);
            const cyskalyr::Vec3 disp = vel * dt;
            const float dispLen = cyskalyr::length(disp);
            if (dispLen <= 1e-10f || dispLen <= minExt * settings.motionThresholdFraction * 0.5f) { // cm
                break;
            }
            const cyskalyr::WorldRigidTransform startTf{bodies.positionAt(i), bodies.rotationAt(i)};
            const cyskalyr::Vec3 dir = disp * (1.0f / dispLen);

            bool found = false;
            BodyId hitBody = BodyId::invalid();
            float hitFraction = 1.0f;
            cyskalyr::Vec3 hitNormal = -dir;
            cyskalyr::DVec3 hitPoint = startTf.translation;

            ShapeCastHit hit{};
            const bool castHit = queries.shapeCast(*bodies.shapes[i], startTf, dir, dispLen, qf, hit);
            if (castHit && hit.fraction * dispLen > kInitialOverlapDistance) {
                found = true;
                hitBody = hit.bodyId;
                hitFraction = hit.fraction;
                hitNormal = hit.normal;
                hitPoint = hit.position;
            } else if (castHit) {
                // The cast starts overlapping a target (resting / rolling contact): that target is handled by the
                // discrete solver. Protect against obstacles ahead with a center ray instead of trusting the
                // degenerate fraction-0 hit (whose normal is just -dir).
                const cyskalyr::DVec3 center = startTf.translation + cyskalyr::DVec3(cyskalyr::rotate(startTf.rotation, bodies.localCom[i]));
                RaycastHit ray{};
                if (queries.raycast(center, dir, dispLen + minExt, qf, ray) && ray.distance > kInitialOverlapDistance) {
                    const cyskalyr::Vec3 rn = cyskalyr::normalizeOr(ray.normal, -dir, 1e-6f);
                    const float cosA = (cyskalyr::max)(-cyskalyr::dot(rn, dir), 1e-3f);
                    const float travel = ray.distance - minExt / cosA;
                    if (travel < dispLen) {
                        found = true;
                        hitBody = ray.bodyId;
                        hitFraction = cyskalyr::clamp(travel / dispLen, 0.0f, 1.0f);
                        hitNormal = rn;
                        hitPoint = ray.position;
                    }
                }
            }
            if (!found) break;

            // Triggers, non-blocking responses and excluded pairs were already rejected by the query (ignoreFn).
            const uint32_t hitIdx = bodies.isValid(hitBody) ? hitBody.index : kInvalidIndex;

            cyskalyr::Vec3 normal = cyskalyr::normalizeOr(hitNormal, -dir, 1e-6f);
            if (cyskalyr::dot(normal, dir) > 0.0f) {
                normal = -normal; // ensure normal opposes incoming motion
            }

            // Shallow impacts are left to the speculative contacts of the discrete solver (no hitch while rolling).
            const float approach = -cyskalyr::dot(normal, dir);
            const float depthWithoutCcd = (1.0f - hitFraction) * dispLen * approach;
            if (depthWithoutCcd < 0.5f * minExt) break;

            // Clamp translation to TOI minus small skin backoff so body never tunnels through obstacle.
            const float skinFrac = cyskalyr::clamp(settings.impactSkin / dispLen, 0.0f, hitFraction);
            const float safeFrac = (cyskalyr::max)(0.0f, hitFraction - skinFrac);
            bodies.setPositionAt(i, startTf.translation + cyskalyr::DVec3(disp) * static_cast<double>(safeFrac));

            // Elastic/frictional impact impulse against the hit body (linear, at the center of mass), from the velocity
            // of the point it is hit at.
            cyskalyr::Vec3 hitVel = cyskalyr::Vec3::zero();
            float invMassHit = 0.0f;
            float restitution = bodies.materials[i].restitution;
            float friction = bodies.materials[i].friction;
            float threshold = bodies.materials[i].restitutionThreshold;
            if (hitIdx != kInvalidIndex) {
                hitVel = velocityAt(bodies, hitIdx, hitPoint);
                invMassHit = bodies.invMass[hitIdx];
                restitution = (cyskalyr::max)(restitution, bodies.materials[hitIdx].restitution);
                const float product = friction * bodies.materials[hitIdx].friction;
                friction = (product > 0.0f) ? cyskalyr::sqrt(product) : 0.0f;
                threshold = (cyskalyr::min)(threshold, bodies.materials[hitIdx].restitutionThreshold);
            }

            const cyskalyr::Vec3 relVel = vel - hitVel;
            const float vn = cyskalyr::dot(relVel, normal);
            if (vn < 0.0f) {
                const float invMassSum = bodies.invMass[i] + invMassHit;
                if (invMassSum > 1e-12f) {
                    const float e = (-vn > threshold) ? restitution : 0.0f;
                    const float jN = -(1.0f + e) * vn / invMassSum;
                    const cyskalyr::Vec3 impN = normal * jN;

                    const cyskalyr::Vec3 vt = relVel - normal * vn;
                    const float vtLen = cyskalyr::length(vt);
                    cyskalyr::Vec3 impT = cyskalyr::Vec3::zero();
                    if (vtLen > 1e-4f && friction > 0.0f) { // cm/s
                        const float jT = (cyskalyr::min)(vtLen / invMassSum, friction * jN);
                        impT = -(vt * (1.0f / vtLen)) * jT;
                    }

                    const cyskalyr::Vec3 totalImp = impN + impT;
                    bodies.setLinearVelocityAt(i, vel + totalImp * bodies.invMass[i]);
                    if (hitIdx != kInvalidIndex && invMassHit > 0.0f) {
                        bodies.setLinearVelocityAt(hitIdx, bodies.linearVelocityAt(hitIdx) - totalImp * invMassHit);
                        if (bodies.sleeping[hitIdx] != 0) wokenSlots.push_back(hitIdx);
                        bodies.sleeping[hitIdx] = 0;
                        bodies.sleepTimer[hitIdx] = 0.0f;
                    }
                }
            }

            if (outImpacts) {
                outImpacts->push_back(CcdImpact{id, hitBody, hitFraction, hitPoint, normal});
            }
        }
    };

    // Every slot, or the candidates in slot order plus the bodies an impact wakes further down the slots: each is
    // visited in its turn, exactly as the loop over every slot visits it. One loop, so that the work on a body
    // stays inlined in it.
    const uint32_t* const slots = candidates != nullptr ? candidates->data() : nullptr;
    const size_t slotCount = candidates != nullptr ? candidates->size() : 0;
    const uint8_t* const ccdEnabled = bodies.ccdEnabled.data();
    size_t next = 0;
    uint32_t last = 0;
    bool visited = false;
    for (uint32_t cursor = 0;;) {
        uint32_t i;
        if (slots == nullptr) {
            if (cursor >= n) break;
            i = cursor++;
        } else {
            i = next < slotCount ? slots[next] : kInvalidIndex;
            for (size_t w = firstWoken; w < wokenSlots.size(); ++w) {
                const uint32_t slot = wokenSlots[w];
                if (slot < i && (!visited || slot > last)) i = slot;
            }
            if (i >= n) break;
            next += (next < slotCount && slots[next] == i) ? 1u : 0u;
            last = i;
            visited = true;
        }
        if (ccdEnabled[i] == 0) continue; // most bodies: nothing else of theirs is read
        resolveBody(i);
    }
}

} // namespace cyphys
