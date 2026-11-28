#include "cyphys/dynamics/Ccd.h"

#include <cmath>

namespace cyphys {

void CcdSystem::resolveFastBodies(
    BodyStorage& bodies,
    const SceneQueries& queries,
    float dt,
    const CcdSettings& settings,
    std::vector<CcdImpact>* outImpacts) const {
    if (dt <= math::kSmallEpsilon) {
        return;
    }

    const uint32_t n = bodies.slotCount();
    for (uint32_t i = 0; i < n; ++i) {
        if (!bodies.alive[i] || bodies.motionType[i] != MotionType::Dynamic) continue;
        if (bodies.sleeping[i] || !bodies.ccdEnabled[i] || !bodies.shapes[i]) continue;

        const Vec3 vel = bodies.linearVelocityAt(i);
        const Vec3 angVel = bodies.angularVelocityAt(i);
        const Vec3 disp = vel * dt;
        const float dispLen = disp.length();

        const Aabb3f localBox = bodies.shapes[i]->localBounds();
        const Vec3 ext = localBox.extents();
        const float minExt = math::max(math::min(ext.x, math::min(ext.y, ext.z)), 1e-3f);
        const float maxRadius = ext.length();
        const float angDisp = angVel.length() * maxRadius * dt;

        // Trigger CCD when linear + angular sweep exceeds fraction of inner radius
        if (dispLen + angDisp <= minExt * settings.motionThresholdFraction) {
            continue;
        }
        if (dispLen <= math::kSmallEpsilon) {
            continue;
        }

        const BodyId id = bodies.idAt(i);
        const WorldTransform startTf{bodies.positionAt(i), bodies.rotationAt(i)};
        const Vec3 dir = disp * (1.0f / dispLen);

        QueryFilter qf{};
        qf.complexity = QueryComplexity::Any;
        qf.filter = bodies.filters[i];
        qf.ignoreBody = id;

        ShapeCastHit hit{};
        if (!queries.shapeCast(*bodies.shapes[i], startTf, dir, dispLen, qf, hit)) {
            continue;
        }

        // Clamp position to TOI minus small skin backoff so body never tunnels through obstacle
        const float skinFrac = math::clamp(settings.impactSkin / dispLen, 0.0f, hit.fraction);
        const float safeFrac = math::max(0.0f, hit.fraction - skinFrac);
        const WorldPos toiPos = startTf.position + Vec3d(disp) * static_cast<double>(safeFrac);
        const Quat toiRot = startTf.rotation.integrate(angVel, dt * safeFrac);
        bodies.setPositionAt(i, toiPos);
        bodies.setRotationAt(i, toiRot);
        bodies.updateWorldInertia(i);

        // Compute elastic/frictional impact impulse against hit body
        Vec3 hitVel = Vec3::zero();
        float invMassHit = 0.0f;
        float combinedRestitution = bodies.materials[i].restitution;
        float combinedFriction = bodies.materials[i].friction;
        uint32_t hitIdx = kInvalidIndex;

        if (bodies.isValid(hit.bodyId)) {
            hitIdx = hit.bodyId.index;
            hitVel = bodies.linearVelocityAt(hitIdx);
            invMassHit = bodies.invMass[hitIdx];
            combinedRestitution = math::max(combinedRestitution, bodies.materials[hitIdx].restitution);
            combinedFriction = math::safeSqrt(combinedFriction * bodies.materials[hitIdx].friction);
        }

        Vec3 normal = hit.normal.normalized(-dir);
        if (normal.dot(dir) > 0.0f) {
            normal = -normal; // ensure normal opposes incoming motion
        }

        const Vec3 relVel = vel - hitVel;
        const float vn = relVel.dot(normal);
        if (vn < 0.0f) {
            const float invMassSum = bodies.invMass[i] + invMassHit;
            if (invMassSum > math::kSmallEpsilon) {
                const float jN = -(1.0f + combinedRestitution) * vn / invMassSum;
                const Vec3 impN = normal * jN;

                // Tangential friction impulse
                const Vec3 vt = relVel - normal * vn;
                const float vtLen = vt.length();
                Vec3 impT = Vec3::zero();
                if (vtLen > math::kEpsilon && combinedFriction > 0.0f) {
                    const float jT = math::min(vtLen / invMassSum, combinedFriction * jN);
                    impT = -(vt * (1.0f / vtLen)) * jT;
                }

                const Vec3 totalImp = impN + impT;
                bodies.setLinearVelocityAt(i, vel + totalImp * bodies.invMass[i]);
                if (hitIdx != kInvalidIndex && invMassHit > 0.0f) {
                    bodies.setLinearVelocityAt(hitIdx, hitVel - totalImp * invMassHit);
                    bodies.sleeping[hitIdx] = 0;
                    bodies.sleepTimer[hitIdx] = 0.0f;
                }
            }
        }

        if (outImpacts) {
            outImpacts->push_back(CcdImpact{id, hit.bodyId, hit.fraction, hit.position, normal});
        }
    }
}

} // namespace cyphys
