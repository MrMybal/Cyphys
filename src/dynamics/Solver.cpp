#include "cyphys/dynamics/Solver.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace cyphys {

namespace {

struct ContactConstraintPoint {
    Vec3 rA = Vec3::zero();
    Vec3 rB = Vec3::zero();
    float baseSeparation = 0.0f;
    float normalMass = 0.0f;
    float tangentMass1 = 0.0f;
    float tangentMass2 = 0.0f;
    float restitutionVel = 0.0f;
    float normalImpulse = 0.0f;
    float tangentImpulse1 = 0.0f;
    float tangentImpulse2 = 0.0f;
};

struct ContactConstraint {
    uint32_t manifoldIdx = 0;
    uint32_t indexA = kInvalidIndex;
    uint32_t indexB = kInvalidIndex;
    Vec3 normal = Vec3::unitY();
    Vec3 tangent1 = Vec3::unitX();
    Vec3 tangent2 = Vec3::unitZ();
    float friction = 0.5f;
    uint8_t pointCount = 0;
    ContactConstraintPoint pts[ContactManifold::kMaxPoints];
};

} // namespace

struct TgsSoftSolver::WorkerScratch {
    std::vector<ContactConstraint> constraints;
    WorkerScratch() { constraints.reserve(256); }
};

TgsSoftSolver::TgsSoftSolver() : warmTable_(16384) {}
TgsSoftSolver::~TgsSoftSolver() = default;

void TgsSoftSolver::clearWarmStartCache() {
    for (auto& s : warmTable_) {
        s.state = 0;
    }
}

TgsSoftSolver::WarmSlot* TgsSoftSolver::findWarmSlot(uint64_t bodyA, uint64_t bodyB, uint32_t featureId) noexcept {
    if (warmTable_.empty()) return nullptr;
    const size_t mask = warmTable_.size() - 1;
    size_t idx = hashWarmKey(bodyA, bodyB, featureId) & mask;
    for (size_t probe = 0; probe < 32; ++probe) {
        auto& slot = warmTable_[idx];
        if (slot.state == 0) return nullptr;
        if (slot.state == 1 && slot.bodyA == bodyA && slot.bodyB == bodyB && slot.featureId == featureId) {
            return &slot;
        }
        idx = (idx + 1) & mask;
    }
    return nullptr;
}

void TgsSoftSolver::upsertWarmSlot(
    uint64_t bodyA,
    uint64_t bodyB,
    uint32_t featureId,
    float nImp,
    float t1Imp,
    float t2Imp,
    uint64_t stepIndex) noexcept {
    if (warmTable_.empty()) return;
    const size_t mask = warmTable_.size() - 1;
    size_t idx = hashWarmKey(bodyA, bodyB, featureId) & mask;
    WarmSlot* firstFree = nullptr;
    for (size_t probe = 0; probe < 32; ++probe) {
        auto& slot = warmTable_[idx];
        if (slot.state == 1 && slot.bodyA == bodyA && slot.bodyB == bodyB && slot.featureId == featureId) {
            slot.normalImpulse = nImp;
            slot.tangentImpulse1 = t1Imp;
            slot.tangentImpulse2 = t2Imp;
            slot.lastStep = stepIndex;
            return;
        }
        if (slot.state == 0) {
            WarmSlot* target = firstFree ? firstFree : &slot;
            *target = WarmSlot{bodyA, bodyB, featureId, 1, nImp, t1Imp, t2Imp, stepIndex};
            return;
        }
        if (slot.state == 2 && !firstFree) {
            firstFree = &slot;
        }
        idx = (idx + 1) & mask;
    }
    if (firstFree) {
        *firstFree = WarmSlot{bodyA, bodyB, featureId, 1, nImp, t1Imp, t2Imp, stepIndex};
    }
}

void TgsSoftSolver::solveIslands(
    BodyStorage& bodies,
    std::vector<ContactManifold>& manifolds,
    const std::vector<Island>& islands,
    size_t activeIslandCount,
    const Vec3& gravity,
    float dt,
    uint64_t stepIndex,
    const SolverSettings& settings,
    IJobSystem& jobSystem,
    const SubstepConstraintHooks* constraintHooks) {
    if (dt <= math::kSmallEpsilon || activeIslandCount == 0) {
        return;
    }

    const size_t workers = (std::max)(size_t{1}, jobSystem.workerCount());
    while (workerScratches_.size() < workers) {
        workerScratches_.push_back(std::make_unique<WorkerScratch>());
    }

    // 1. Deterministic warm-start lookup (zero allocation via flat preallocated table)
    if (settings.warmStarting) {
        for (auto& m : manifolds) {
            if (m.isTrigger || m.pointCount == 0) continue;
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                if (const auto* slot = findWarmSlot(m.bodyA.packed(), m.bodyB.packed(), m.points[p].featureId)) {
                    m.points[p].normalImpulse = slot->normalImpulse;
                    m.points[p].tangentImpulse1 = slot->tangentImpulse1;
                    m.points[p].tangentImpulse2 = slot->tangentImpulse2;
                } else {
                    m.points[p].normalImpulse = 0.0f;
                    m.points[p].tangentImpulse1 = 0.0f;
                    m.points[p].tangentImpulse2 = 0.0f;
                }
            }
        }
    }

    // 2. Parallel island solve: pack context into single pointer so std::function stays strictly in SBO (0 heap allocs!)
    struct ParallelSolveCtx {
        TgsSoftSolver* self;
        BodyStorage* bodies;
        std::vector<ContactManifold>* manifolds;
        const std::vector<Island>* islands;
        Vec3 gravity;
        float dt;
        const SolverSettings* settings;
        const SubstepConstraintHooks* hooks;
    } ctx{this, &bodies, &manifolds, &islands, gravity, dt, &settings, constraintHooks};

    jobSystem.parallelFor(activeIslandCount, 1, [&ctx](size_t begin, size_t end, size_t workerIdx) {
        for (size_t i = begin; i < end; ++i) {
            ctx.self->solveSingleIsland(
                *ctx.bodies, *ctx.manifolds, (*ctx.islands)[i],
                ctx.gravity, ctx.dt, *ctx.settings, ctx.hooks, workerIdx);
        }
    });

    // 3. Deterministic warm-start cache update & stale entry eviction (zero allocation)
    if (settings.warmStarting) {
        for (const auto& m : manifolds) {
            if (m.isTrigger || m.pointCount == 0) continue;
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                upsertWarmSlot(
                    m.bodyA.packed(), m.bodyB.packed(), m.points[p].featureId,
                    m.points[p].normalImpulse, m.points[p].tangentImpulse1, m.points[p].tangentImpulse2,
                    stepIndex);
            }
        }
        if ((stepIndex & 31ull) == 0ull) {
            for (auto& slot : warmTable_) {
                if (slot.state == 1 && stepIndex > slot.lastStep + 4) {
                    slot.state = 2;
                }
            }
        }
    }
}

void TgsSoftSolver::solveSingleIsland(
    BodyStorage& bodies,
    std::vector<ContactManifold>& manifolds,
    const Island& island,
    const Vec3& gravity,
    float dt,
    const SolverSettings& settings,
    const SubstepConstraintHooks* constraintHooks,
    size_t workerIdx) {
    if (island.bodyIndices.empty() || island.allSleeping) {
        return;
    }

    // Wake all bodies in an active island
    for (uint32_t idx : island.bodyIndices) {
        bodies.sleeping[idx] = 0;
    }

    const uint32_t substeps = (std::max)(1u, settings.substeps);
    const float h = dt / static_cast<float>(substeps);
    const float invH = 1.0f / h;

    // TGS Soft parameters (Erin Catto / Box2D v3 formulation)
    const float omega = math::kTwoPi * math::max(settings.contactHertz, 1.0f);
    const float a1 = 2.0f * math::max(settings.contactDampingRatio, 0.1f) + h * omega;
    const float a2 = h * omega * a1;
    const float a3 = 1.0f / (1.0f + a2);
    const float biasRate = omega / a1;
    const float massScale = a2 * a3;
    const float impulseScale = a3;

    // Reuse per-worker scratch vector (zero steady-state heap allocations during step!)
    auto& constraints = workerScratches_[workerIdx < workerScratches_.size() ? workerIdx : 0]->constraints;
    constraints.clear();

    // Build initial constraint list once from manifolds (in island-local coordinates)
    for (uint32_t mi : island.manifoldIndices) {
        const ContactManifold& m = manifolds[mi];
        if (m.pointCount == 0 || m.isTrigger) continue;

        ContactConstraint cc{};
        cc.manifoldIdx = mi;
        cc.indexA = m.indexA;
        cc.indexB = m.indexB;
        cc.normal = m.normal;
        computeOrthonormalBasis(cc.normal, cc.tangent1, cc.tangent2);
        cc.friction = m.friction;
        cc.pointCount = m.pointCount;

        const Vec3 posA = island.frame.toLocal(bodies.positionAt(m.indexA));
        const Vec3 posB = island.frame.toLocal(bodies.positionAt(m.indexB));
        const Vec3 vA = bodies.linearVelocityAt(m.indexA);
        const Vec3 wA = bodies.angularVelocityAt(m.indexA);
        const Vec3 vB = bodies.linearVelocityAt(m.indexB);
        const Vec3 wB = bodies.angularVelocityAt(m.indexB);

        const float invMA = bodies.invMass[m.indexA];
        const float invMB = bodies.invMass[m.indexB];
        const Mat3 invIA = bodies.worldInvInertia[m.indexA];
        const Mat3 invIB = bodies.worldInvInertia[m.indexB];

        for (uint8_t p = 0; p < m.pointCount; ++p) {
            const ContactPoint& cp = m.points[p];
            ContactConstraintPoint& ccp = cc.pts[p];
            // Note: NarrowPhase already computed cp.worldPointA/B in the world/island-relative space;
            // compute exact rA/rB from local points rotated by current body rotation for full LWC invariance!
            ccp.rA = bodies.rotationAt(m.indexA).rotate(cp.localPointA);
            ccp.rB = bodies.rotationAt(m.indexB).rotate(cp.localPointB);
            ccp.baseSeparation = cp.separation;

            auto effMass = [&](const Vec3& axis) noexcept -> float {
                const Vec3 rnA = ccp.rA.cross(axis);
                const Vec3 rnB = ccp.rB.cross(axis);
                const float k = invMA + invMB
                    + rnA.dot(invIA * rnA)
                    + rnB.dot(invIB * rnB);
                return (k > math::kSmallEpsilon) ? (1.0f / k) : 0.0f;
            };

            ccp.normalMass = effMass(cc.normal);
            ccp.tangentMass1 = effMass(cc.tangent1);
            ccp.tangentMass2 = effMass(cc.tangent2);

            // Relative approach velocity for restitution (applied on substep 0 only)
            const Vec3 vRel = (vB + wB.cross(ccp.rB)) - (vA + wA.cross(ccp.rA));
            const float vn = vRel.dot(cc.normal);
            if (vn < -m.restitutionThreshold && m.restitution > 0.0f) {
                ccp.restitutionVel = -m.restitution * vn;
            } else {
                ccp.restitutionVel = 0.0f;
            }

            // Warm start impulse (represents a single substep's impulse from previous frame)
            ccp.normalImpulse = settings.warmStarting ? cp.normalImpulse : 0.0f;
            ccp.tangentImpulse1 = settings.warmStarting ? cp.tangentImpulse1 : 0.0f;
            ccp.tangentImpulse2 = settings.warmStarting ? cp.tangentImpulse2 : 0.0f;
        }
        constraints.push_back(cc);
    }

    auto applyImpulse = [&](uint32_t idxA, uint32_t idxB, const Vec3& rA, const Vec3& rB, const Vec3& P) noexcept {
        const float imA = bodies.invMass[idxA];
        if (imA > 0.0f) {
            bodies.velX[idxA] -= P.x * imA;
            bodies.velY[idxA] -= P.y * imA;
            bodies.velZ[idxA] -= P.z * imA;
            const Vec3 dwA = bodies.worldInvInertia[idxA] * rA.cross(P);
            bodies.angVelX[idxA] -= dwA.x;
            bodies.angVelY[idxA] -= dwA.y;
            bodies.angVelZ[idxA] -= dwA.z;
        }
        const float imB = bodies.invMass[idxB];
        if (imB > 0.0f) {
            bodies.velX[idxB] += P.x * imB;
            bodies.velY[idxB] += P.y * imB;
            bodies.velZ[idxB] += P.z * imB;
            const Vec3 dwB = bodies.worldInvInertia[idxB] * rB.cross(P);
            bodies.angVelX[idxB] += dwB.x;
            bodies.angVelY[idxB] += dwB.y;
            bodies.angVelZ[idxB] += dwB.z;
        }
    };

    auto solveContacts = [&](bool useBias, bool applyRestitution) {
        for (auto& cc : constraints) {
            const uint32_t iA = cc.indexA;
            const uint32_t iB = cc.indexB;
            const Vec3 n = cc.normal;
            const Vec3 t1 = cc.tangent1;
            const Vec3 t2 = cc.tangent2;

            // Current relative body positions & rotations for live separation & lever arms
            const Vec3 pA = island.frame.toLocal(bodies.positionAt(iA));
            const Vec3 pB = island.frame.toLocal(bodies.positionAt(iB));
            const Quat qA = bodies.rotationAt(iA);
            const Quat qB = bodies.rotationAt(iB);
            const ContactManifold& origM = manifolds[cc.manifoldIdx];

            for (uint8_t p = 0; p < cc.pointCount; ++p) {
                auto& ccp = cc.pts[p];
                const Vec3 rA = qA.rotate(origM.points[p].localPointA);
                const Vec3 rB = qB.rotate(origM.points[p].localPointB);
                ccp.rA = rA;
                ccp.rB = rB;
                const Vec3 wA_pt = pA + rA;
                const Vec3 wB_pt = pB + rB;
                const float liveSep = (wB_pt - wA_pt).dot(n);

                Vec3 vA = bodies.linearVelocityAt(iA);
                Vec3 wA = bodies.angularVelocityAt(iA);
                Vec3 vB = bodies.linearVelocityAt(iB);
                Vec3 wB = bodies.angularVelocityAt(iB);

                // 1. Normal impulse with TGS Soft bias (exact Erin Catto / Box2D v3 equilibrium)
                const Vec3 vRel = (vB + wB.cross(rB)) - (vA + wA.cross(rA));
                const float vn = vRel.dot(n);

                float bias = 0.0f;
                float mScale = 1.0f;
                float iScale = 0.0f;
                if (useBias) {
                    if (liveSep > 0.0f) {
                        // Speculative contact: prevent penetration within substep h
                        bias = -liveSep * invH;
                    } else {
                        // Soft penetration push-out (no deadzone so spring equilibrium is exact)
                        bias = math::min(-biasRate * liveSep, settings.maxPushOutVelocity);
                        mScale = massScale;
                        iScale = impulseScale;
                    }
                    if (applyRestitution && ccp.restitutionVel > bias) {
                        bias = ccp.restitutionVel;
                        mScale = 1.0f;
                        iScale = 0.0f;
                    }
                }

                float djN = ccp.normalMass * mScale * (bias - vn) - iScale * ccp.normalImpulse;
                const float oldN = ccp.normalImpulse;
                ccp.normalImpulse = math::max(oldN + djN, 0.0f);
                djN = ccp.normalImpulse - oldN;
                if (djN != 0.0f) {
                    applyImpulse(iA, iB, rA, rB, n * djN);
                }

                // 2. Coupled 2D Coulomb friction
                if (cc.friction > 0.0f && ccp.normalImpulse > 0.0f) {
                    vA = bodies.linearVelocityAt(iA);
                    wA = bodies.angularVelocityAt(iA);
                    vB = bodies.linearVelocityAt(iB);
                    wB = bodies.angularVelocityAt(iB);
                    const Vec3 vRelT = (vB + wB.cross(rB)) - (vA + wA.cross(rA));

                    const float vt1 = vRelT.dot(t1);
                    const float vt2 = vRelT.dot(t2);
                    const float newT1 = ccp.tangentImpulse1 - ccp.tangentMass1 * vt1;
                    const float newT2 = ccp.tangentImpulse2 - ccp.tangentMass2 * vt2;

                    const float maxF = cc.friction * ccp.normalImpulse;
                    const float magSq = newT1 * newT1 + newT2 * newT2;
                    float clampedT1 = newT1;
                    float clampedT2 = newT2;
                    if (magSq > maxF * maxF) {
                        const float scale = maxF / std::sqrt(magSq);
                        clampedT1 *= scale;
                        clampedT2 *= scale;
                    }
                    const float dT1 = clampedT1 - ccp.tangentImpulse1;
                    const float dT2 = clampedT2 - ccp.tangentImpulse2;
                    ccp.tangentImpulse1 = clampedT1;
                    ccp.tangentImpulse2 = clampedT2;
                    applyImpulse(iA, iB, rA, rB, t1 * dT1 + t2 * dT2);
                }
            }
        }
    };

    for (uint32_t sub = 0; sub < substeps; ++sub) {
        // 1. Integrate forces, gravity, and damping into velocities
        for (uint32_t idx : island.bodyIndices) {
            const float im = bodies.invMass[idx];
            if (im <= 0.0f) continue;

            Vec3 v = bodies.linearVelocityAt(idx);
            Vec3 w = bodies.angularVelocityAt(idx);
            const Vec3 f{bodies.forceX[idx], bodies.forceY[idx], bodies.forceZ[idx]};
            const Vec3 t{bodies.torqueX[idx], bodies.torqueY[idx], bodies.torqueZ[idx]};

            v += (gravity * bodies.gravityFactor[idx] + f * im) * h;
            w += (bodies.worldInvInertia[idx] * t) * h;

            const float linDamp = 1.0f / (1.0f + h * bodies.linearDamping[idx]);
            const float angDamp = 1.0f / (1.0f + h * bodies.angularDamping[idx]);
            v *= linDamp;
            w *= angDamp;

            bodies.setLinearVelocityAt(idx, v);
            bodies.setAngularVelocityAt(idx, w);
        }

        // 2. Prepare joints/constraints for this substep
        if (constraintHooks && constraintHooks->prepare) {
            constraintHooks->prepare(island, h, sub == 0 && settings.warmStarting);
        }

        // 3. Warm-start every substep using the previous substep's converged impulse (TGS Soft)
        if (settings.warmStarting) {
            for (auto& cc : constraints) {
                const Quat qA = bodies.rotationAt(cc.indexA);
                const Quat qB = bodies.rotationAt(cc.indexB);
                const ContactManifold& origM = manifolds[cc.manifoldIdx];
                for (uint8_t p = 0; p < cc.pointCount; ++p) {
                    auto& ccp = cc.pts[p];
                    ccp.rA = qA.rotate(origM.points[p].localPointA);
                    ccp.rB = qB.rotate(origM.points[p].localPointB);
                    const Vec3 P = cc.normal * ccp.normalImpulse
                                 + cc.tangent1 * ccp.tangentImpulse1
                                 + cc.tangent2 * ccp.tangentImpulse2;
                    if (P.lengthSq() > 0.0f) {
                        applyImpulse(cc.indexA, cc.indexB, ccp.rA, ccp.rB, P);
                    }
                }
            }
        } else {
            for (auto& cc : constraints) {
                for (uint8_t p = 0; p < cc.pointCount; ++p) {
                    cc.pts[p].normalImpulse = 0.0f;
                    cc.pts[p].tangentImpulse1 = 0.0f;
                    cc.pts[p].tangentImpulse2 = 0.0f;
                }
            }
        }

        // 4. Velocity iterations (TGS Soft contacts + joints)
        for (uint32_t iter = 0; iter < settings.velocityIterations; ++iter) {
            if (constraintHooks && constraintHooks->solveVelocity) {
                constraintHooks->solveVelocity(island, h, true);
            }
            solveContacts(true, sub == 0 && iter == 0);
        }

        // 5. Integrate positions & rotations in double (LWC) via island-local step
        for (uint32_t idx : island.bodyIndices) {
            const Vec3 v = bodies.linearVelocityAt(idx);
            const Vec3 w = bodies.angularVelocityAt(idx);

            bodies.posX[idx] += static_cast<double>(v.x * h);
            bodies.posY[idx] += static_cast<double>(v.y * h);
            bodies.posZ[idx] += static_cast<double>(v.z * h);

            const Quat qNext = bodies.rotationAt(idx).integrate(w, h);
            bodies.setRotationAt(idx, qNext);
            bodies.updateWorldInertia(idx);
        }

        // 6. Relaxation iterations (zero position bias -> eliminates residual bounce/jitter on stacks!)
        for (uint32_t rel = 0; rel < settings.relaxationIterations; ++rel) {
            if (constraintHooks && constraintHooks->solveVelocity) {
                constraintHooks->solveVelocity(island, h, false);
            }
            solveContacts(false, false);
        }
    }

    // Write back final accumulated impulses to manifolds for warm-starting & contact events
    for (const auto& cc : constraints) {
        auto& m = manifolds[cc.manifoldIdx];
        for (uint8_t p = 0; p < cc.pointCount; ++p) {
            m.points[p].normalImpulse = cc.pts[p].normalImpulse;
            m.points[p].tangentImpulse1 = cc.pts[p].tangentImpulse1;
            m.points[p].tangentImpulse2 = cc.pts[p].tangentImpulse2;
        }
    }

    // Clear forces/torques and evaluate island sleep
    const float linThreshSq = settings.sleepLinearThreshold * settings.sleepLinearThreshold;
    const float angThreshSq = settings.sleepAngularThreshold * settings.sleepAngularThreshold;
    float minSleepTime = std::numeric_limits<float>::max();
    bool canSleepIsland = true;

    for (uint32_t idx : island.bodyIndices) {
        bodies.forceX[idx] = bodies.forceY[idx] = bodies.forceZ[idx] = 0.0f;
        bodies.torqueX[idx] = bodies.torqueY[idx] = bodies.torqueZ[idx] = 0.0f;

        if (!bodies.allowSleep[idx]) {
            canSleepIsland = false;
            bodies.sleepTimer[idx] = 0.0f;
            continue;
        }

        const float vSq = bodies.linearVelocityAt(idx).lengthSq();
        const float wSq = bodies.angularVelocityAt(idx).lengthSq();
        if (vSq <= linThreshSq && wSq <= angThreshSq) {
            bodies.sleepTimer[idx] += dt;
        } else {
            bodies.sleepTimer[idx] = 0.0f;
        }
        minSleepTime = math::min(minSleepTime, bodies.sleepTimer[idx]);
    }

    if (canSleepIsland && minSleepTime >= settings.sleepTimeThreshold) {
        for (uint32_t idx : island.bodyIndices) {
            bodies.sleeping[idx] = 1;
            bodies.setLinearVelocityAt(idx, Vec3::zero());
            bodies.setAngularVelocityAt(idx, Vec3::zero());
        }
    }
}

} // namespace cyphys
