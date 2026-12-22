// Per-contact steps of the TGS Soft solver, shared by the island solve of Solver.cpp (one thread per island)
// and the large-island solve of SolverLargeIsland.cpp (constraints of one island coloured and solved in
// parallel). Each function is the body of one loop of the island solve, unchanged: a small island gives the
// same bits as before they were moved here.
#pragma once

#include "cyphys/dynamics/Solver.h"
#include "core/FpMode.h"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <exception>
#include <memory>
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

namespace solver_detail {

using ContactConstraint = TgsSoftSolver::ContactConstraint;

/// Grows a scratch buffer (never shrinks: steady state performs no allocation).
template <typename T>
void growWithHeadroom(std::vector<T>& v, size_t needed, const T& fill = T{}) {
    if (v.size() >= needed) return;
    v.resize((std::max)(needed, size_t{64}), fill);
}

inline void applyImpulsePair(
    cyskalyr::Vec3& vA, cyskalyr::Vec3& wA, float mA, const SymMat3& iA,
    cyskalyr::Vec3& vB, cyskalyr::Vec3& wB, float mB, const SymMat3& iB,
    const cyskalyr::Vec3& rA, const cyskalyr::Vec3& rB, const cyskalyr::Vec3& P) noexcept {
    vA -= P * mA;
    wA -= iA * cyskalyr::cross(rA, P);
    vB += P * mB;
    wB += iB * cyskalyr::cross(rB, P);
}

/// Constants of the contact solve for one island step.
struct ContactSolveParams {
    Softness soft;
    float slop = 0.0f;
    float maxPush = 0.0f;
    float invH = 0.0f;
};

[[nodiscard]] inline ContactSolveParams contactSolveParams(const SolverSettings& settings, float h) noexcept {
    const float invH = 1.0f / h;
    // TGS Soft contact softness (Box2D v3), stiffness clamped to a quarter of the substep rate.
    const float contactHertz = (cyskalyr::min)((cyskalyr::max)(settings.contactHertz, 1.0f), 0.25f * invH);
    ContactSolveParams p;
    p.soft = makeSoftness(contactHertz, (cyskalyr::max)(settings.contactDampingRatio, 0.1f), h);
    p.slop = (cyskalyr::max)(settings.allowedPenetration, 0.0f);
    p.maxPush = settings.maxPushOutVelocity;
    p.invH = invH;
    return p;
}

/// Gathers one island body into its solver body (inertia frozen for the step).
inline void gatherSolverBody(SolverBody& b, SolverBodyMotion& mo, const BodyStorage& bodies, uint32_t idx,
                             const cyskalyr::Vec3& gravity, float h) noexcept {
    const float im = bodies.invMass[idx];
    b.v = bodies.linearVelocityAt(idx);
    b.w = bodies.angularVelocityAt(idx);
    b.invMass = im;
    b.invI = SymMat3::fromUpper(bodies.worldInvInertia[idx]);
    mo.dp = cyskalyr::Vec3::zero();
    mo.dq = cyskalyr::Quat::identity();
    mo.dtheta = cyskalyr::Vec3::zero();
    const cyskalyr::Vec3 f{bodies.forceX[idx], bodies.forceY[idx], bodies.forceZ[idx]};
    const cyskalyr::Vec3 t{bodies.torqueX[idx], bodies.torqueY[idx], bodies.torqueZ[idx]};
    mo.dv = (gravity * bodies.gravityFactor[idx] + f * im) * h;
    mo.dw = (b.invI * t) * h;
    b.linearDampingFactor = 1.0f / (1.0f + h * bodies.linearDamping[idx]);
    b.angularDampingFactor = 1.0f / (1.0f + h * bodies.angularDamping[idx]);
}

/// True when the manifold becomes a contact constraint (points, not a trigger, at least one dynamic body).
[[nodiscard]] inline bool isSolvedContact(const ContactManifold& m, const BodyStorage& bodies) noexcept {
    if (m.pointCount == 0 || m.isTrigger) return false;
    return bodies.motionType[m.indexA] == MotionType::Dynamic || bodies.motionType[m.indexB] == MotionType::Dynamic;
}

/// Prepares the constraint of manifold `mi` (once per step). `proxy` is this constraint's own solver body for
/// its static or kinematic side, in the array of `sb`; its motion, at the same index of `mo`, is that of moveProxy.
inline void prepareContactConstraint(
    ContactConstraint& cc, const ContactManifold& m, uint32_t mi, const BodyStorage& bodies,
    SolverBody* sb, SolverBodyMotion* mo, const uint32_t* bodyToLocal, SolverBody* proxy, bool warmStarting) noexcept {
    const bool dynA = bodies.motionType[m.indexA] == MotionType::Dynamic;
    const bool dynB = bodies.motionType[m.indexB] == MotionType::Dynamic;
    auto bind = [&](uint32_t idx, bool dyn) -> SolverBody* {
        if (dyn) return sb + bodyToLocal[idx];
        SolverBody& p = *proxy;
        p = SolverBody{};
        mo[proxy - sb] = SolverBodyMotion{};
        p.v = bodies.linearVelocityAt(idx); // kinematic velocity (zero for static bodies)
        p.w = bodies.angularVelocityAt(idx);
        return &p;
    };
    cc.a = bind(m.indexA, dynA);
    cc.b = bind(m.indexB, dynB);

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
        pt.anchorA = fpm::rotate(qA, cp.localPointA - comA);
        pt.anchorB = fpm::rotate(qB, cp.localPointB - comB);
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

        pt.normalImpulse = warmStarting ? cp.normalImpulse : 0.0f;
        pt.tangentImpulse1 = warmStarting ? cp.tangentImpulse1 : 0.0f;
        pt.tangentImpulse2 = warmStarting ? cp.tangentImpulse2 : 0.0f;
        pt.maxNormalImpulse = 0.0f;
        pt.totalNormalImpulse = 0.0f;
    }
}

/// `sb` and `mo` are the island's solver bodies and their motions (same indices).
inline void updateContactSeparation(ContactConstraint& cc, const SolverBody* sb, const SolverBodyMotion* mo) noexcept {
    const SolverBodyMotion& A = mo[cc.a - sb];
    const SolverBodyMotion& B = mo[cc.b - sb];
    const cyskalyr::Vec3 dp = B.dp - A.dp;
    for (uint32_t p = 0; p < cc.pointCount; ++p) {
        ContactConstraint::Point& pt = cc.points[p];
        // Linearised rotation: a contact point of a rolling sphere is not a material point, an exact
        // rotation of the anchor would open a fake gap of r (1 - cos(w dt)) and let the ball sink.
        const cyskalyr::Vec3 d = dp + (cyskalyr::cross(B.dtheta, pt.anchorB) - cyskalyr::cross(A.dtheta, pt.anchorA));
        pt.separation = pt.baseSeparation + cyskalyr::dot(d, cc.normal);
    }
}

inline void warmStartContact(ContactConstraint& cc) noexcept {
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

inline void solveContact(ContactConstraint& cc, bool useBias, const ContactSolveParams& prm) noexcept {
    SolverBody& A = *cc.a;
    SolverBody& B = *cc.b;
    const float mA = A.invMass;
    const float mB = B.invMass;
    const SymMat3& iA = A.invI;
    const SymMat3& iB = B.invI;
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
            bias = s * prm.invH;
        } else if (useBias) {
            bias = (cyskalyr::max)(prm.soft.biasRate * (cyskalyr::min)(s + prm.slop, 0.0f), -prm.maxPush);
            mScale = prm.soft.massScale;
            iScale = prm.soft.impulseScale;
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

/// Impulse delivered during this substep = final accumulated impulse of the substep.
inline void accumulateContactImpulse(ContactConstraint& cc) noexcept {
    for (uint32_t p = 0; p < cc.pointCount; ++p) {
        cc.points[p].totalNormalImpulse += cc.points[p].normalImpulse;
    }
}

/// Restitution after all substeps (Box2D v3): only for points that were approaching faster than the threshold
/// before the solve and actually received a normal impulse (no bounce from speculative points).
inline void restituteContact(ContactConstraint& cc) noexcept {
    if (cc.restitution <= 0.0f) return;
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

/// Writes the accumulated impulses back to the manifold (warm starting and contact events).
inline void writeBackContact(const ContactConstraint& cc, std::vector<ContactManifold>& manifolds) noexcept {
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

inline void integrateVelocity(SolverBody& b, const SolverBodyMotion& mo) noexcept {
    b.v = (b.v + mo.dv) * b.linearDampingFactor;
    b.w = (b.w + mo.dw) * b.angularDampingFactor;
}

inline void integratePosition(const SolverBody& b, SolverBodyMotion& mo, float h) noexcept {
    mo.dp += b.v * h;
    mo.dtheta += b.w * h;
    mo.dq = fpm::integrateRotation(mo.dq, b.w, h);
}

/// The kinematic side of a contact advances with the dynamic bodies, substep after substep: the pose the contact was
/// found at is the one of the beginning of the step, and the body itself moves after the solve. Only what the
/// separations read (no dq). Islands that touch no moving kinematic body have nothing to advance.
inline void moveProxy(const SolverBody& p, SolverBodyMotion& mo, float h) noexcept {
    mo.dp += p.v * h;
    mo.dtheta += p.w * h;
}

/// COM-correct pose update (origin += R0*c + dp - R1*c), velocities, world inertia.
inline void scatterSolverBody(const SolverBody& b, const SolverBodyMotion& mo, BodyStorage& bodies, uint32_t idx) noexcept {
    const cyskalyr::Quat q0 = bodies.rotationAt(idx);
    const cyskalyr::Quat q1 = fpm::normalizeOr(fpm::multiply(mo.dq, q0), cyskalyr::Quat::identity(), 1e-6f);
    const cyskalyr::Vec3& c = bodies.localCom[idx];
    cyskalyr::Vec3 shift = cyskalyr::Vec3::zero();
    if (c.x != 0.0f || c.y != 0.0f || c.z != 0.0f) {
        shift = fpm::rotate(q0, c) - fpm::rotate(q1, c);
    }
    bodies.posX[idx] += static_cast<double>(mo.dp.x) + static_cast<double>(shift.x);
    bodies.posY[idx] += static_cast<double>(mo.dp.y) + static_cast<double>(shift.y);
    bodies.posZ[idx] += static_cast<double>(mo.dp.z) + static_cast<double>(shift.z);
    bodies.setRotationAt(idx, q1);
    bodies.setLinearVelocityAt(idx, b.v);
    bodies.setAngularVelocityAt(idx, b.w);
    bodies.updateWorldInertia(idx);
}

/// Clears forces / torques of the island and puts it to sleep when every body rested long enough.
inline void evaluateIslandSleep(const Island& island, BodyStorage& bodies, const SolverSettings& settings, float dt) noexcept {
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


// ---------------------------------------------------------------------------------------------------------------
// Large-island solve (SolverLargeIsland.cpp)
// ---------------------------------------------------------------------------------------------------------------

/// Colours of the contact graph; contacts that find no free colour are solved one by one ("overflow").
inline constexpr uint32_t kMaxContactColors = 32;

/// What the wide solver keeps of a contact between its preparation (constraint order: the manifolds are read
/// front to back) and the packing of its batch. No tangents and no effective masses: the batch computes them
/// four at a time. The manifold write-back reads relativeVelocity here.
struct WideContactPrep {
    struct Point {
        cyskalyr::Vec3 rA = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 rB = cyskalyr::Vec3::zero();
        float separation = 0.0f;
        float normalImpulse = 0.0f;
        float tangentImpulse1 = 0.0f;
        float tangentImpulse2 = 0.0f;
        /// Normal relative velocity before the solve (restitution input and contact events).
        float relativeVelocity = 0.0f;
    };

    /// Solver body of each side: island body or the constraint's own proxy.
    uint32_t bodyA = kInvalidIndex;
    uint32_t bodyB = kInvalidIndex;
    uint32_t manifoldIdx = 0;
    uint32_t pointCount = 0;
    cyskalyr::Vec3 normal = cyskalyr::Vec3::zero();
    float friction = 0.0f;
    float restitution = 0.0f;
    float restitutionThreshold = 0.0f;
    Point points[ContactManifold::kMaxPoints];
};

/// One contact point of four constraints, one lane each: the two lever arms and the scalars. r x u and
/// invI (r x u) are computed in the kernels from the lever arms, the batch axes and the bodies' inertia (same
/// operations as when they were stored, so the same bits).
struct alignas(64) WideContactPoint {
    float rA[3][4];
    float rB[3][4];
    float baseSeparation[4];
    float separation[4];
    float normalMass[4];
    float tangentMass1[4];
    float tangentMass2[4];
    float normalImpulse[4];
    float tangentImpulse1[4];
    float tangentImpulse2[4];
    float maxNormalImpulse[4];
    float totalNormalImpulse[4];
};
static_assert(sizeof(WideContactPoint) == 256);

/// Four contact constraints of one colour (no two lanes share a dynamic body). A lane past the colour's end has
/// constraint = kInvalidIndex; a point past a lane's point count has zero masses, impulses and lever arms, so it
/// applies nothing. Its points are LargeIslandState::points[pointBegin .. pointBegin + pointCount).
struct alignas(64) WideContactBatch {
    /// Solver body of each side (island body or the constraint's own proxy), kInvalidIndex for an empty lane.
    uint32_t bodyA[4];
    uint32_t bodyB[4];
    /// Island constraint of each lane.
    uint32_t constraint[4];
    /// Largest point count of the four lanes.
    uint32_t pointCount;
    uint32_t pointBegin;
    uint32_t padding[2];
    float normal[3][4];
    float tangent1[3][4];
    float tangent2[3][4];
    float friction[4];
    float restitution[4];
    float restitutionThreshold[4];
};
static_assert(sizeof(WideContactBatch) == 256);

/// Prepares manifold `mi` for the wide solver (once per step): bodies, lever arms, pre-solve velocity and the
/// impulses to start from, with the operations of prepareContactConstraint. `proxy` is this constraint's own solver
/// body for its static or kinematic side, in the array of `sb`; its motion, at the same index of `mo`, is that of
/// moveProxy.
inline void prepareWideContact(
    WideContactPrep& wp, const ContactManifold& m, uint32_t mi, const BodyStorage& bodies,
    SolverBody* sb, SolverBodyMotion* mo, const uint32_t* bodyToLocal, SolverBody* proxy, bool warmStarting) noexcept {
    const bool dynA = bodies.motionType[m.indexA] == MotionType::Dynamic;
    const bool dynB = bodies.motionType[m.indexB] == MotionType::Dynamic;
    auto bind = [&](uint32_t idx, bool dyn) -> SolverBody* {
        if (dyn) return sb + bodyToLocal[idx];
        SolverBody& p = *proxy;
        p = SolverBody{};
        mo[proxy - sb] = SolverBodyMotion{};
        p.v = bodies.linearVelocityAt(idx); // kinematic velocity (zero for static bodies)
        p.w = bodies.angularVelocityAt(idx);
        return &p;
    };
    const SolverBody& A = *bind(m.indexA, dynA);
    const SolverBody& B = *bind(m.indexB, dynB);
    wp.bodyA = static_cast<uint32_t>(&A - sb);
    wp.bodyB = static_cast<uint32_t>(&B - sb);
    wp.manifoldIdx = mi;
    wp.pointCount = m.pointCount;
    wp.normal = m.normal;
    wp.friction = m.friction;
    wp.restitution = m.restitution;
    wp.restitutionThreshold = m.restitutionThreshold;

    const cyskalyr::Quat qA = bodies.rotationAt(m.indexA);
    const cyskalyr::Quat qB = bodies.rotationAt(m.indexB);
    const cyskalyr::Vec3 comA = dynA ? bodies.localCom[m.indexA] : cyskalyr::Vec3::zero();
    const cyskalyr::Vec3 comB = dynB ? bodies.localCom[m.indexB] : cyskalyr::Vec3::zero();
    for (uint8_t p = 0; p < m.pointCount; ++p) {
        const ContactPoint& cp = m.points[p];
        WideContactPrep::Point& pt = wp.points[p];
        pt.rA = fpm::rotate(qA, cp.localPointA - comA);
        pt.rB = fpm::rotate(qB, cp.localPointB - comB);
        pt.separation = cp.separation;
        const cyskalyr::Vec3 vRel = (B.v + cyskalyr::cross(B.w, pt.rB)) - (A.v + cyskalyr::cross(A.w, pt.rA));
        pt.relativeVelocity = cyskalyr::dot(vRel, wp.normal);
        pt.normalImpulse = warmStarting ? cp.normalImpulse : 0.0f;
        pt.tangentImpulse1 = warmStarting ? cp.tangentImpulse1 : 0.0f;
        pt.tangentImpulse2 = warmStarting ? cp.tangentImpulse2 : 0.0f;
    }
}

enum class StageKind : uint8_t {
    Gather,
    Prepare,
    Pack,
    HookPrepare,
    IntegrateVelocity,
    HookWarmStart,
    WarmStartColor,
    WarmStartOverflow,
    HookSolve,
    SolveColor,
    SolveOverflow,
    IntegratePosition,
    MoveProxies,
    UpdateSeparation,
    HookPositions,
    Accumulate,
    RestituteColor,
    RestituteOverflow,
    HookFinalize,
    WriteBack,
    Scatter,
    Sleep,
};

/// One step of the staged solve: items [begin, begin + count) cut into blocks of blockSize, then joints
/// [jointBegin, jointBegin + jointCount) of the coloured joint list cut into blocks of jointBlockSize. Every block
/// of a stage is independent; a stage starts when the previous one is complete.
struct SolverStage {
    StageKind kind = StageKind::Gather;
    bool useBias = false;
    /// Solve stages: refresh the separations first (positions just moved) / add the impulses to the step totals.
    bool updateSeparation = false;
    bool accumulate = false;
    uint32_t begin = 0;
    uint32_t count = 0;
    uint32_t blockSize = 1;
    uint32_t jointBegin = 0;
    uint32_t jointCount = 0;
    uint32_t jointBlockSize = 1;
    /// Blocks of the items; the joint blocks follow.
    uint32_t itemBlocks = 0;
    uint32_t blockCount = 0;
};

struct StageSync {
    alignas(64) std::atomic<uint32_t> claimed{0};
    alignas(64) std::atomic<uint32_t> done{0};
};

} // namespace solver_detail

/// Scratch of the large-island solve, reused from step to step (grows only).
struct TgsSoftSolver::LargeIslandState {
    /// Island constraint -> manifold index.
    std::vector<uint32_t> constraintManifold;
    /// Island constraint -> colour (kMaxContactColors = overflow).
    std::vector<uint8_t> constraintColor;
    /// Colours used by each island body.
    std::vector<uint32_t> bodyColors;
    std::vector<solver_detail::WideContactBatch> batches;
    std::vector<solver_detail::WideContactPoint> points;
    /// Island constraint -> point count.
    std::vector<uint8_t> constraintPoints;
    /// Island constraint -> 4 * batch + lane (coloured constraints only).
    std::vector<uint32_t> constraintSlot;
    /// Coloured constraints between Prepare and Pack, and until the write-back.
    std::vector<solver_detail::WideContactPrep> prep;
    /// Overflow constraints, in constraint order (the first overflowCount entries).
    std::vector<uint32_t> overflow;
    uint32_t overflowCount = 0;
    /// Joints (values of Island::constraintIndices) by colour, island order inside a colour; the last range,
    /// colour kMaxContactColors, holds the joints left without a colour.
    std::vector<uint32_t> jointList;
    std::vector<uint8_t> jointColor;
    uint32_t colorJointBegin[solver_detail::kMaxContactColors + 2] = {};
    uint32_t colorBatchBegin[solver_detail::kMaxContactColors + 1] = {};
    std::vector<solver_detail::SolverStage> stages;
    std::unique_ptr<solver_detail::StageSync[]> sync;
    size_t syncCapacity = 0;
    /// First exception thrown by a block (a constraint hook); the other blocks are skipped and it is rethrown.
    std::atomic<bool> failed{false};
    std::exception_ptr error;
};

} // namespace cyphys
