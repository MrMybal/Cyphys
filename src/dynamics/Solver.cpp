#include <CyInsightLib/Macros.hpp>
#include "cyphys/dynamics/Solver.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace cyphys {

/// Per-manifold contact constraint prepared once per step (Box2D v3 layout: anchors relative to the centers of
/// mass at the beginning of the step, effective masses with the frozen inertia, separation updated from the
/// position deltas of the solver bodies).
struct TgsSoftSolver::ContactConstraint {
    struct Point {
        cyskalyr::Vec3 anchorA = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 anchorB = cyskalyr::Vec3::zero();
        /// Separation at the beginning of the step; current separation =
        /// base + dot(dpB - dpA + dthetaB x rB - dthetaA x rA, n) (TGS linearised rotation, PhysX style).
        float baseSeparation = 0.0f;
        /// Current separation, refreshed once per substep phase (positions are constant during iterations).
        float separation = 0.0f;
        float normalMass = 0.0f;
        float tangentMass1 = 0.0f;
        float tangentMass2 = 0.0f;
        float normalImpulse = 0.0f;
        float tangentImpulse1 = 0.0f;
        float tangentImpulse2 = 0.0f;
        float maxNormalImpulse = 0.0f;
        float totalNormalImpulse = 0.0f;
        float relativeVelocity = 0.0f;
    };

    SolverBody* a = nullptr;
    SolverBody* b = nullptr;
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    cyskalyr::Vec3 tangent1 = cyskalyr::Vec3::unitY();
    cyskalyr::Vec3 tangent2 = cyskalyr::Vec3::unitX();
    float friction = 0.5f;
    float restitution = 0.0f;
    float restitutionThreshold = 1.0f;
    uint32_t manifoldIdx = 0;
    uint32_t pointCount = 0;
    Point points[ContactManifold::kMaxPoints];
};

namespace {

constexpr size_t kInitialWarmCapacity = 16384; // power of two
constexpr uint64_t kWarmEvictionPeriod = 32;
constexpr uint64_t kWarmMaxAge = 4;

/// Grows a scratch buffer (never shrinks: steady state performs no allocation).
template <typename T>
void growWithHeadroom(std::vector<T>& v, size_t needed, const T& fill = T{}) {
    if (v.size() >= needed) return;
    v.resize((std::max)(needed, size_t{64}), fill);
}

inline void applyImpulsePair(
    cyskalyr::Vec3& vA, cyskalyr::Vec3& wA, float mA, const cyskalyr::Mat3& iA,
    cyskalyr::Vec3& vB, cyskalyr::Vec3& wB, float mB, const cyskalyr::Mat3& iB,
    const cyskalyr::Vec3& rA, const cyskalyr::Vec3& rB, const cyskalyr::Vec3& P) noexcept {
    vA -= P * mA;
    wA -= iA * cyskalyr::cross(rA, P);
    vB += P * mB;
    wB += iB * cyskalyr::cross(rB, P);
}

} // namespace

TgsSoftSolver::TgsSoftSolver()
    : warmTable_(kInitialWarmCapacity), warmScratch_(kInitialWarmCapacity) {}

TgsSoftSolver::~TgsSoftSolver() = default;

void TgsSoftSolver::clearWarmStartCache() {
    std::fill(warmTable_.begin(), warmTable_.end(), WarmSlot{});
    warmOccupied_ = 0;
}

uint32_t TgsSoftSolver::findWarmSlot(uint64_t bodyA, uint64_t bodyB, uint32_t featureId) const noexcept {
    const size_t size = warmTable_.size();
    const size_t mask = size - 1;
    size_t idx = hashWarmKey(bodyA, bodyB, featureId) & mask;
    // Load factor is kept <= 1/2, so an empty slot always terminates the probe sequence.
    for (size_t probe = 0; probe < size; ++probe) {
        const WarmSlot& slot = warmTable_[idx];
        if (slot.state == 0) return kInvalidIndex;
        if (slot.bodyA == bodyA && slot.bodyB == bodyB && slot.featureId == featureId) {
            return static_cast<uint32_t>(idx);
        }
        idx = (idx + 1) & mask;
    }
    return kInvalidIndex;
}

void TgsSoftSolver::insertWarmSlot(std::vector<WarmSlot>& table, const WarmSlot& value) noexcept {
    const size_t size = table.size();
    const size_t mask = size - 1;
    size_t idx = hashWarmKey(value.bodyA, value.bodyB, value.featureId) & mask;
    for (size_t probe = 0; probe < size; ++probe) {
        WarmSlot& slot = table[idx];
        if (slot.state == 0) {
            slot = value;
            slot.state = 1;
            return;
        }
        idx = (idx + 1) & mask;
    }
}

void TgsSoftSolver::upsertWarmSlot(const WarmSlot& value) noexcept {
    const size_t size = warmTable_.size();
    const size_t mask = size - 1;
    size_t idx = hashWarmKey(value.bodyA, value.bodyB, value.featureId) & mask;
    for (size_t probe = 0; probe < size; ++probe) {
        WarmSlot& slot = warmTable_[idx];
        if (slot.state == 0) {
            slot = value;
            slot.state = 1;
            ++warmOccupied_;
            return;
        }
        if (slot.bodyA == value.bodyA && slot.bodyB == value.bodyB && slot.featureId == value.featureId) {
            slot = value;
            slot.state = 1;
            return;
        }
        idx = (idx + 1) & mask;
    }
}

void TgsSoftSolver::rebuildWarmTable(size_t newCapacity, uint64_t stepIndex, bool evictStale) {
    // Rehash into the preallocated scratch table (allocates only when the capacity grows).
    if (warmScratch_.size() != newCapacity) {
        warmScratch_.assign(newCapacity, WarmSlot{});
    } else {
        std::fill(warmScratch_.begin(), warmScratch_.end(), WarmSlot{});
    }
    size_t count = 0;
    for (const WarmSlot& slot : warmTable_) {
        if (slot.state != 1) continue;
        if (evictStale && stepIndex > slot.lastStep + kWarmMaxAge) continue;
        insertWarmSlot(warmScratch_, slot);
        ++count;
    }
    warmTable_.swap(warmScratch_);
    warmOccupied_ = count;
    if (warmScratch_.size() != newCapacity) {
        warmScratch_.assign(newCapacity, WarmSlot{});
    }
}

void TgsSoftSolver::solveIslands(
    BodyStorage& bodies,
    std::vector<ContactManifold>& manifolds,
    const std::vector<Island>& islands,
    size_t activeIslandCount,
    const cyskalyr::Vec3& gravity,
    float dt,
    uint64_t stepIndex,
    const SolverSettings& settings,
    IJobSystem& jobSystem,
    const SubstepConstraintHooks* constraintHooks) {
    CYI_SCOPE("Cyphys/Solver/islands");
    if (dt <= 1e-12f || activeIslandCount == 0) {
        return;
    }

    const uint32_t substeps = (std::max)(1u, settings.substeps);
    const float h = dt / static_cast<float>(substeps);
    const size_t manifoldCount = manifolds.size();

    // 1. Warm-start lookup: parallel and read-only on the table. The slot found for each point is remembered so the
    //    write-back does not hash again. Impulses are rescaled when the substep length changed (variable dt or
    //    substep count).
    // Scratch sizes follow the capacity of the caller's containers, so they only grow when those grow.
    growWithHeadroom(warmRefs_, manifolds.capacity() * ContactManifold::kMaxPoints, kInvalidIndex);
    if (settings.warmStarting) {
        struct LookupCtx {
            TgsSoftSolver* self;
            std::vector<ContactManifold>* manifolds;
            float h;
        } lctx{this, &manifolds, h};
        jobSystem.parallelFor(manifoldCount, 64, [&lctx](size_t begin, size_t end, size_t) {
            for (size_t mi = begin; mi < end; ++mi) {
                ContactManifold& m = (*lctx.manifolds)[mi];
                uint32_t* refs = lctx.self->warmRefs_.data() + mi * ContactManifold::kMaxPoints;
                if (m.isTrigger) {
                    for (uint8_t p = 0; p < m.pointCount; ++p) refs[p] = kInvalidIndex;
                    continue;
                }
                const uint64_t a = m.bodyA.packed();
                const uint64_t b = m.bodyB.packed();
                for (uint8_t p = 0; p < m.pointCount; ++p) {
                    ContactPoint& cp = m.points[p];
                    const uint32_t ref = lctx.self->findWarmSlot(a, b, cp.featureId);
                    refs[p] = ref;
                    if (ref != kInvalidIndex) {
                        const WarmSlot& slot = lctx.self->warmTable_[ref];
                        const float scale = (slot.substepDt > 0.0f) ? (lctx.h / slot.substepDt) : 0.0f;
                        cp.normalImpulse = slot.normalImpulse * scale;
                        cp.tangentImpulse1 = slot.tangentImpulse1 * scale;
                        cp.tangentImpulse2 = slot.tangentImpulse2 * scale;
                    } else {
                        cp.normalImpulse = 0.0f;
                        cp.tangentImpulse1 = 0.0f;
                        cp.tangentImpulse2 = 0.0f;
                    }
                }
            }
        });
    }

    // 2. Per-island scratch ranges (prefix sums, serial & deterministic). Each island owns a disjoint range of the
    //    shared buffers, so scratch ownership never depends on IJobSystem worker indices.
    growWithHeadroom(islandBodyOffset_, islands.size());
    growWithHeadroom(islandContactOffset_, islands.size());
    size_t bodyTotal = 0;
    size_t contactTotal = 0;
    for (size_t i = 0; i < activeIslandCount; ++i) {
        const Island& isl = islands[i];
        islandBodyOffset_[i] = bodyTotal;
        islandContactOffset_[i] = contactTotal;
        if (isl.allSleeping || isl.bodyIndices.empty()) continue;
        // One proxy solver body per manifold for its static / kinematic side.
        bodyTotal += isl.bodyIndices.size() + isl.manifoldIndices.size();
        contactTotal += isl.manifoldIndices.size();
    }
    // bodyTotal <= slots + manifolds (one proxy per manifold), contactTotal <= manifolds.
    growWithHeadroom(solverBodies_, (std::max)(bodyTotal, static_cast<size_t>(bodies.slotCount()) + manifolds.capacity()));
    growWithHeadroom(contactConstraints_, (std::max)(contactTotal, manifolds.capacity()));
    growWithHeadroom(bodyToLocal_, static_cast<size_t>(bodies.slotCount()), kInvalidIndex);

    // 3. Parallel island solve: pack context into a single pointer so std::function stays in its small buffer.
    struct ParallelSolveCtx {
        TgsSoftSolver* self;
        BodyStorage* bodies;
        std::vector<ContactManifold>* manifolds;
        const std::vector<Island>* islands;
        cyskalyr::Vec3 gravity;
        float dt;
        const SolverSettings* settings;
        const SubstepConstraintHooks* hooks;
    } ctx{this, &bodies, &manifolds, &islands, gravity, dt, &settings, constraintHooks};

    jobSystem.parallelFor(activeIslandCount, 1, [&ctx](size_t begin, size_t end, size_t) {
        for (size_t i = begin; i < end; ++i) {
            ctx.self->solveSingleIsland(
                *ctx.bodies, *ctx.manifolds, (*ctx.islands)[i], i,
                ctx.gravity, ctx.dt, *ctx.settings, ctx.hooks);
        }
    });

    // 4. Deterministic warm-start cache write-back (serial, manifold order). Found slots are updated in place;
    //    the table grows (rehash) instead of silently dropping impulses.
    if (settings.warmStarting) {
        size_t misses = 0;
        for (size_t mi = 0; mi < manifoldCount; ++mi) {
            const ContactManifold& m = manifolds[mi];
            if (m.isTrigger) continue;
            const uint32_t* refs = warmRefs_.data() + mi * ContactManifold::kMaxPoints;
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                if (refs[p] == kInvalidIndex) ++misses;
            }
        }
        bool refsValid = true;
        if ((warmOccupied_ + misses) * 2 > warmTable_.size()) {
            size_t cap = warmTable_.size();
            while ((warmOccupied_ + misses) * 2 > cap) cap *= 2;
            rebuildWarmTable(cap, stepIndex, false);
            refsValid = false;
        }
        for (size_t mi = 0; mi < manifoldCount; ++mi) {
            const ContactManifold& m = manifolds[mi];
            if (m.isTrigger) continue;
            const uint32_t* refs = warmRefs_.data() + mi * ContactManifold::kMaxPoints;
            const uint64_t a = m.bodyA.packed();
            const uint64_t b = m.bodyB.packed();
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                const ContactPoint& cp = m.points[p];
                const WarmSlot value{a, b, cp.featureId, 1u, cp.normalImpulse, cp.tangentImpulse1,
                                     cp.tangentImpulse2, h, stepIndex};
                if (refsValid && refs[p] != kInvalidIndex) {
                    warmTable_[refs[p]] = value;
                } else {
                    upsertWarmSlot(value);
                }
            }
        }
        // Periodic eviction of stale entries (rebuild instead of tombstones: probe chains stay short).
        if ((stepIndex % kWarmEvictionPeriod) == 0ull) {
            rebuildWarmTable(warmTable_.size(), stepIndex, true);
        }
    }
}

void TgsSoftSolver::solveSingleIsland(
    BodyStorage& bodies,
    std::vector<ContactManifold>& manifolds,
    const Island& island,
    size_t islandIndex,
    const cyskalyr::Vec3& gravity,
    float dt,
    const SolverSettings& settings,
    const SubstepConstraintHooks* constraintHooks) {
    CYI_SCOPE("Cyphys/Solver/island");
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

    // TGS Soft contact softness (Box2D v3), stiffness clamped to a quarter of the substep rate.
    const float contactHertz = (cyskalyr::min)((cyskalyr::max)(settings.contactHertz, 1.0f), 0.25f * invH);
    const Softness soft = makeSoftness(contactHertz, (cyskalyr::max)(settings.contactDampingRatio, 0.1f), h);
    const float slop = (cyskalyr::max)(settings.allowedPenetration, 0.0f);
    const float maxPush = settings.maxPushOutVelocity;

    // 1. Gather island bodies into the compact solver array (inertia frozen for the step).
    SolverBody* const sb = solverBodies_.data() + islandBodyOffset_[islandIndex];
    const uint32_t nb = static_cast<uint32_t>(island.bodyIndices.size());
    for (uint32_t k = 0; k < nb; ++k) {
        const uint32_t idx = island.bodyIndices[k];
        bodyToLocal_[idx] = k;
        SolverBody& b = sb[k];
        const float im = bodies.invMass[idx];
        b.v = bodies.linearVelocityAt(idx);
        b.w = bodies.angularVelocityAt(idx);
        b.invMass = im;
        b.invI = bodies.worldInvInertia[idx];
        b.dp = cyskalyr::Vec3::zero();
        b.dq = cyskalyr::Quat::identity();
        b.dtheta = cyskalyr::Vec3::zero();
        const cyskalyr::Vec3 f{bodies.forceX[idx], bodies.forceY[idx], bodies.forceZ[idx]};
        const cyskalyr::Vec3 t{bodies.torqueX[idx], bodies.torqueY[idx], bodies.torqueZ[idx]};
        b.dv = (gravity * bodies.gravityFactor[idx] + f * im) * h;
        b.dw = (b.invI * t) * h;
        b.linearDampingFactor = 1.0f / (1.0f + h * bodies.linearDamping[idx]);
        b.angularDampingFactor = 1.0f / (1.0f + h * bodies.angularDamping[idx]);
    }

    // 2. Prepare contact constraints once per step.
    ContactConstraint* const cons = contactConstraints_.data() + islandContactOffset_[islandIndex];
    SolverBody* const proxies = sb + nb;
    uint32_t consCount = 0;
    for (uint32_t mi : island.manifoldIndices) {
        const ContactManifold& m = manifolds[mi];
        if (m.pointCount == 0 || m.isTrigger) continue;
        const bool dynA = bodies.motionType[m.indexA] == MotionType::Dynamic;
        const bool dynB = bodies.motionType[m.indexB] == MotionType::Dynamic;
        if (!dynA && !dynB) continue;

        ContactConstraint& cc = cons[consCount];
        auto bind = [&](uint32_t idx, bool dyn) -> SolverBody* {
            if (dyn) return sb + bodyToLocal_[idx];
            SolverBody& p = proxies[consCount];
            p = SolverBody{};
            p.v = bodies.linearVelocityAt(idx); // kinematic velocity (zero for static bodies)
            p.w = bodies.angularVelocityAt(idx);
            return &p;
        };
        cc.a = bind(m.indexA, dynA);
        cc.b = bind(m.indexB, dynB);
        ++consCount;

        cc.manifoldIdx = mi;
        cc.normal = m.normal;
        const cyskalyr::OrthonormalBasis basis = cyskalyr::stableOrthonormalBasis(cc.normal);
        cc.tangent1 = basis.tangent;
        cc.tangent2 = basis.bitangent;
        cc.friction = m.friction;
        cc.restitution = m.restitution;
        cc.restitutionThreshold = m.restitutionThreshold;
        cc.pointCount = m.pointCount;

        const cyskalyr::Quat qA = bodies.rotationAt(m.indexA);
        const cyskalyr::Quat qB = bodies.rotationAt(m.indexB);
        const cyskalyr::Vec3 comA = dynA ? bodies.localCom[m.indexA] : cyskalyr::Vec3::zero();
        const cyskalyr::Vec3 comB = dynB ? bodies.localCom[m.indexB] : cyskalyr::Vec3::zero();
        const SolverBody& A = *cc.a;
        const SolverBody& B = *cc.b;

        for (uint8_t p = 0; p < m.pointCount; ++p) {
            const ContactPoint& cp = m.points[p];
            ContactConstraint::Point& pt = cc.points[p];
            // Lever arms relative to the centers of mass (local points are relative to the body origins).
            pt.anchorA = cyskalyr::rotate(qA, cp.localPointA - comA);
            pt.anchorB = cyskalyr::rotate(qB, cp.localPointB - comB);
            pt.baseSeparation = cp.separation;
            pt.separation = cp.separation;

            auto effMass = [&](const cyskalyr::Vec3& axis) noexcept -> float {
                const cyskalyr::Vec3 rnA = cyskalyr::cross(pt.anchorA, axis);
                const cyskalyr::Vec3 rnB = cyskalyr::cross(pt.anchorB, axis);
                const float k = A.invMass + B.invMass + cyskalyr::dot(rnA, A.invI * rnA) + cyskalyr::dot(rnB, B.invI * rnB);
                return (k > 1e-12f) ? (1.0f / k) : 0.0f;
            };
            pt.normalMass = effMass(cc.normal);
            pt.tangentMass1 = effMass(cc.tangent1);
            pt.tangentMass2 = effMass(cc.tangent2);

            // Pre-solve normal relative velocity (restitution input and contact events).
            const cyskalyr::Vec3 vRel = (B.v + cyskalyr::cross(B.w, pt.anchorB)) - (A.v + cyskalyr::cross(A.w, pt.anchorA));
            pt.relativeVelocity = cyskalyr::dot(vRel, cc.normal);

            pt.normalImpulse = settings.warmStarting ? cp.normalImpulse : 0.0f;
            pt.tangentImpulse1 = settings.warmStarting ? cp.tangentImpulse1 : 0.0f;
            pt.tangentImpulse2 = settings.warmStarting ? cp.tangentImpulse2 : 0.0f;
            pt.maxNormalImpulse = 0.0f;
            pt.totalNormalImpulse = 0.0f;
        }
    }

    const IslandSolveContext hookCtx{
        &island, &bodies, sb, bodyToLocal_.data(), &settings, dt, h, invH, substeps, settings.warmStarting};
    const bool hasJoints = constraintHooks != nullptr && !island.constraintIndices.empty();
    if (hasJoints && constraintHooks->prepare) {
        constraintHooks->prepare(hookCtx);
    }

    auto updateSeparations = [&]() noexcept {
        for (uint32_t c = 0; c < consCount; ++c) {
            ContactConstraint& cc = cons[c];
            const SolverBody& A = *cc.a;
            const SolverBody& B = *cc.b;
            const cyskalyr::Vec3 dp = B.dp - A.dp;
            for (uint32_t p = 0; p < cc.pointCount; ++p) {
                ContactConstraint::Point& pt = cc.points[p];
                // Linearised rotation: a contact point of a rolling sphere is not a material point, an exact
                // rotation of the anchor would open a fake gap of r (1 - cos(w dt)) and let the ball sink.
                const cyskalyr::Vec3 d = dp + (cyskalyr::cross(B.dtheta, pt.anchorB) - cyskalyr::cross(A.dtheta, pt.anchorA));
                pt.separation = pt.baseSeparation + cyskalyr::dot(d, cc.normal);
            }
        }
    };

    auto warmStartContacts = [&]() noexcept {
        for (uint32_t c = 0; c < consCount; ++c) {
            ContactConstraint& cc = cons[c];
            SolverBody& A = *cc.a;
            SolverBody& B = *cc.b;
            cyskalyr::Vec3 vA = A.v, wA = A.w, vB = B.v, wB = B.w;
            for (uint32_t p = 0; p < cc.pointCount; ++p) {
                const ContactConstraint::Point& pt = cc.points[p];
                const cyskalyr::Vec3 P = cc.normal * pt.normalImpulse + cc.tangent1 * pt.tangentImpulse1
                             + cc.tangent2 * pt.tangentImpulse2;
                applyImpulsePair(vA, wA, A.invMass, A.invI, vB, wB, B.invMass, B.invI, pt.anchorA, pt.anchorB, P);
            }
            A.v = vA; A.w = wA; B.v = vB; B.w = wB;
        }
    };

    auto solveContacts = [&](bool useBias) noexcept {
        for (uint32_t c = 0; c < consCount; ++c) {
            ContactConstraint& cc = cons[c];
            SolverBody& A = *cc.a;
            SolverBody& B = *cc.b;
            const float mA = A.invMass;
            const float mB = B.invMass;
            const cyskalyr::Mat3& iA = A.invI;
            const cyskalyr::Mat3& iB = B.invI;
            cyskalyr::Vec3 vA = A.v, wA = A.w, vB = B.v, wB = B.w;
            const cyskalyr::Vec3 n = cc.normal;

            // 1. Non-penetration (TGS Soft, Box2D v3).
            for (uint32_t p = 0; p < cc.pointCount; ++p) {
                ContactConstraint::Point& pt = cc.points[p];
                const float s = pt.separation;
                float bias = 0.0f;
                float mScale = 1.0f;
                float iScale = 0.0f;
                if (s > 0.0f) {
                    // Speculative: allow the gap to close within this substep (also during relaxation).
                    bias = s * invH;
                } else if (useBias) {
                    bias = (cyskalyr::max)(soft.biasRate * (cyskalyr::min)(s + slop, 0.0f), -maxPush);
                    mScale = soft.massScale;
                    iScale = soft.impulseScale;
                }
                const cyskalyr::Vec3 dv = (vB + cyskalyr::cross(wB, pt.anchorB)) - (vA + cyskalyr::cross(wA, pt.anchorA));
                const float vn = cyskalyr::dot(dv, n);
                const float impulse = -pt.normalMass * mScale * (vn + bias) - iScale * pt.normalImpulse;
                const float newImpulse = (cyskalyr::max)(pt.normalImpulse + impulse, 0.0f);
                const float applied = newImpulse - pt.normalImpulse;
                pt.normalImpulse = newImpulse;
                pt.maxNormalImpulse = (cyskalyr::max)(pt.maxNormalImpulse, newImpulse);
                if (applied != 0.0f) {
                    applyImpulsePair(vA, wA, mA, iA, vB, wB, mB, iB, pt.anchorA, pt.anchorB, n * applied);
                }
            }

            // 2. Coupled 2D Coulomb friction, always clamped (|jT| <= mu * jN, so it vanishes with jN).
            for (uint32_t p = 0; p < cc.pointCount; ++p) {
                ContactConstraint::Point& pt = cc.points[p];
                const cyskalyr::Vec3 dv = (vB + cyskalyr::cross(wB, pt.anchorB)) - (vA + cyskalyr::cross(wA, pt.anchorA));
                const float vt1 = cyskalyr::dot(dv, cc.tangent1);
                const float vt2 = cyskalyr::dot(dv, cc.tangent2);
                float newT1 = pt.tangentImpulse1 - pt.tangentMass1 * vt1;
                float newT2 = pt.tangentImpulse2 - pt.tangentMass2 * vt2;
                const float maxF = cc.friction * pt.normalImpulse;
                const float magSq = newT1 * newT1 + newT2 * newT2;
                if (magSq > maxF * maxF) {
                    const float scale = (magSq > 0.0f) ? (maxF / cyskalyr::sqrt(magSq)) : 0.0f;
                    newT1 *= scale;
                    newT2 *= scale;
                }
                const float dT1 = newT1 - pt.tangentImpulse1;
                const float dT2 = newT2 - pt.tangentImpulse2;
                pt.tangentImpulse1 = newT1;
                pt.tangentImpulse2 = newT2;
                if (dT1 != 0.0f || dT2 != 0.0f) {
                    applyImpulsePair(vA, wA, mA, iA, vB, wB, mB, iB, pt.anchorA, pt.anchorB,
                                     cc.tangent1 * dT1 + cc.tangent2 * dT2);
                }
            }
            A.v = vA; A.w = wA; B.v = vB; B.w = wB;
        }
    };

    for (uint32_t sub = 0; sub < substeps; ++sub) {
        // 1. Integrate gravity, forces and damping into velocities (increments precomputed once per step).
        for (uint32_t k = 0; k < nb; ++k) {
            SolverBody& b = sb[k];
            b.v = (b.v + b.dv) * b.linearDampingFactor;
            b.w = (b.w + b.dw) * b.angularDampingFactor;
        }

        // 2. Warm start joints then contacts with the accumulated impulses (TGS Soft).
        if (hasJoints && constraintHooks->warmStart) {
            constraintHooks->warmStart(hookCtx);
        }
        if (settings.warmStarting) {
            warmStartContacts();
        }
        // Separations are current: they were refreshed after the previous position integration.

        // 3. Velocity iterations with soft position bias.
        for (uint32_t iter = 0; iter < settings.velocityIterations; ++iter) {
            if (hasJoints && constraintHooks->solveVelocity) {
                constraintHooks->solveVelocity(hookCtx, true);
            }
            solveContacts(true);
        }

        // 4. Integrate COM positions and rotations (deltas relative to the beginning of the step).
        for (uint32_t k = 0; k < nb; ++k) {
            SolverBody& b = sb[k];
            b.dp += b.v * h;
            b.dtheta += b.w * h;
            b.dq = cyskalyr::integrateRotation(b.dq, b.w, h);
        }
        updateSeparations();
        if (hasJoints && constraintHooks->positionsUpdated) {
            constraintHooks->positionsUpdated(hookCtx);
        }

        // 5. Relaxation iterations (no position bias, speculative contacts still honoured).
        for (uint32_t rel = 0; rel < settings.relaxationIterations; ++rel) {
            if (hasJoints && constraintHooks->solveVelocity) {
                constraintHooks->solveVelocity(hookCtx, false);
            }
            solveContacts(false);
        }

        // Impulse delivered during this substep = final accumulated impulse of the substep.
        for (uint32_t c = 0; c < consCount; ++c) {
            ContactConstraint& cc = cons[c];
            for (uint32_t p = 0; p < cc.pointCount; ++p) {
                cc.points[p].totalNormalImpulse += cc.points[p].normalImpulse;
            }
        }
    }

    // 6. Restitution pass after all substeps (Box2D v3): only for points that were approaching faster than the
    //    threshold before the solve and actually received a normal impulse (no bounce from speculative points).
    for (uint32_t c = 0; c < consCount; ++c) {
        ContactConstraint& cc = cons[c];
        if (cc.restitution <= 0.0f) continue;
        SolverBody& A = *cc.a;
        SolverBody& B = *cc.b;
        cyskalyr::Vec3 vA = A.v, wA = A.w, vB = B.v, wB = B.w;
        for (uint32_t p = 0; p < cc.pointCount; ++p) {
            ContactConstraint::Point& pt = cc.points[p];
            if (pt.relativeVelocity > -cc.restitutionThreshold || pt.maxNormalImpulse == 0.0f) continue;
            const cyskalyr::Vec3 dv = (vB + cyskalyr::cross(wB, pt.anchorB)) - (vA + cyskalyr::cross(wA, pt.anchorA));
            const float vn = cyskalyr::dot(dv, cc.normal);
            const float impulse = -pt.normalMass * (vn + cc.restitution * pt.relativeVelocity);
            const float newImpulse = (cyskalyr::max)(pt.normalImpulse + impulse, 0.0f);
            const float applied = newImpulse - pt.normalImpulse;
            pt.normalImpulse = newImpulse;
            pt.maxNormalImpulse = (cyskalyr::max)(pt.maxNormalImpulse, newImpulse);
            pt.totalNormalImpulse += applied;
            if (applied != 0.0f) {
                applyImpulsePair(vA, wA, A.invMass, A.invI, vB, wB, B.invMass, B.invI,
                                 pt.anchorA, pt.anchorB, cc.normal * applied);
            }
        }
        A.v = vA; A.w = wA; B.v = vB; B.w = wB;
    }

    if (hasJoints && constraintHooks->finalize) {
        constraintHooks->finalize(hookCtx);
    }

    // 7. Scatter: COM-correct pose update (origin += R0*c + dp - R1*c), velocities, world inertia.
    for (uint32_t k = 0; k < nb; ++k) {
        const uint32_t idx = island.bodyIndices[k];
        const SolverBody& b = sb[k];
        const cyskalyr::Quat q0 = bodies.rotationAt(idx);
        const cyskalyr::Quat q1 = cyskalyr::normalizeOr(b.dq * q0, cyskalyr::Quat::identity(), 1e-6f);
        const cyskalyr::Vec3& c = bodies.localCom[idx];
        cyskalyr::Vec3 shift = cyskalyr::Vec3::zero();
        if (c.x != 0.0f || c.y != 0.0f || c.z != 0.0f) {
            shift = cyskalyr::rotate(q0, c) - cyskalyr::rotate(q1, c);
        }
        bodies.posX[idx] += static_cast<double>(b.dp.x) + static_cast<double>(shift.x);
        bodies.posY[idx] += static_cast<double>(b.dp.y) + static_cast<double>(shift.y);
        bodies.posZ[idx] += static_cast<double>(b.dp.z) + static_cast<double>(shift.z);
        bodies.setRotationAt(idx, q1);
        bodies.setLinearVelocityAt(idx, b.v);
        bodies.setAngularVelocityAt(idx, b.w);
        bodies.updateWorldInertia(idx);
    }

    // Write back accumulated impulses for warm starting & contact events.
    for (uint32_t c = 0; c < consCount; ++c) {
        const ContactConstraint& cc = cons[c];
        ContactManifold& m = manifolds[cc.manifoldIdx];
        for (uint32_t p = 0; p < cc.pointCount; ++p) {
            const ContactConstraint::Point& pt = cc.points[p];
            ContactPoint& cp = m.points[p];
            cp.normalImpulse = pt.normalImpulse;
            cp.tangentImpulse1 = pt.tangentImpulse1;
            cp.tangentImpulse2 = pt.tangentImpulse2;
            cp.relativeVelocity = pt.relativeVelocity;
            cp.maxNormalImpulse = pt.maxNormalImpulse;
            cp.totalNormalImpulse = pt.totalNormalImpulse;
        }
    }

    // Clear forces/torques and evaluate island sleep
    const float linThreshSq = settings.sleepLinearThreshold * settings.sleepLinearThreshold;
    const float angThreshSq = settings.sleepAngularThreshold * settings.sleepAngularThreshold;
    float minSleepTime = (std::numeric_limits<float>::max)();
    bool canSleepIsland = !island.touchesMovingKinematic;

    for (uint32_t idx : island.bodyIndices) {
        bodies.forceX[idx] = bodies.forceY[idx] = bodies.forceZ[idx] = 0.0f;
        bodies.torqueX[idx] = bodies.torqueY[idx] = bodies.torqueZ[idx] = 0.0f;

        if (!bodies.allowSleep[idx] || island.touchesMovingKinematic) {
            canSleepIsland = false;
            bodies.sleepTimer[idx] = 0.0f;
            continue;
        }

        const float vSq = cyskalyr::lengthSquared(bodies.linearVelocityAt(idx));
        const float wSq = cyskalyr::lengthSquared(bodies.angularVelocityAt(idx));
        if (vSq <= linThreshSq && wSq <= angThreshSq) {
            bodies.sleepTimer[idx] += dt;
        } else {
            bodies.sleepTimer[idx] = 0.0f;
        }
        minSleepTime = (cyskalyr::min)(minSleepTime, bodies.sleepTimer[idx]);
    }

    if (canSleepIsland && minSleepTime >= settings.sleepTimeThreshold) {
        for (uint32_t idx : island.bodyIndices) {
            bodies.sleeping[idx] = 1;
            bodies.setLinearVelocityAt(idx, cyskalyr::Vec3::zero());
            bodies.setAngularVelocityAt(idx, cyskalyr::Vec3::zero());
        }
    }
}

} // namespace cyphys
