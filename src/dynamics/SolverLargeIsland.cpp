// Large-island solve: the contacts of one island are coloured so that no two contacts of a colour share a dynamic
// body, then solved colour after colour, the contacts of a colour in parallel and four at a time with SIMD
// (Box2D v3's graph colouring and wide contact solver, in 3D).
//
// Determinism. The colouring is a serial greedy pass in island constraint order, so colours and batches depend
// only on the island. Inside a stage every block touches its own data (bodies of one colour, items of one range),
// so the result does not depend on which thread runs which block, nor on the thread count. The wide kernels use
// lane-wise IEEE operations only (src/dynamics/Wide4.h), which a CYPHYS_ENABLE_SIMD=OFF build reproduces.
//
// Scheduling. Every task runs the whole stage list: it claims blocks of the current stage with an atomic counter
// and, once none is left, waits until the blocks claimed by the other tasks are done. A task that has not started
// has claimed nothing, so a single task can always finish every stage alone: no deadlock whatever the job system
// runs concurrently.
#include <CyInsightLib/Macros.hpp>
#include "cyphys/dynamics/Solver.h"
#include "dynamics/SolverInternal.h"
#include "dynamics/Wide4.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstring>
#include <thread>

#if defined(_M_X64) || defined(_M_IX86) || defined(__x86_64__) || defined(__i386__)
#include <emmintrin.h>
#define CYPHYS_SPIN_PAUSE() _mm_pause()
#elif defined(__aarch64__) || defined(_M_ARM64)
#define CYPHYS_SPIN_PAUSE() std::atomic_signal_fence(std::memory_order_seq_cst)
#else
#define CYPHYS_SPIN_PAUSE() std::atomic_signal_fence(std::memory_order_seq_cst)
#endif

namespace cyphys {

namespace {

using namespace solver_detail;
using wide::F4;
using wide::V4;

constexpr uint32_t kBodyBlock = 128;
constexpr uint32_t kBatchBlock = 4;
constexpr uint32_t kConstraintBlock = 64;
constexpr uint32_t kJointBlock = 16;

/// Grows by half again, so an island that grows a little each step does not allocate each step.
template <typename T>
void growScratch(std::vector<T>& v, size_t needed) {
    if (v.size() >= needed) return;
    v.resize((std::max)(needed + needed / 2, size_t{64}));
}

struct IndexRange {
    const uint32_t* first;
    const uint32_t* last;
    const uint32_t* begin() const noexcept { return first; }
    const uint32_t* end() const noexcept { return last; }
};

IndexRange overflowOf(const TgsSoftSolver::LargeIslandState& s) noexcept {
    return {s.overflow.data(), s.overflow.data() + s.overflowCount};
}

// ---- Lane gathers -------------------------------------------------------------------------------------------

// Each gather reads four floats per body: a Vec3 and the float after it (left unchanged on the way back).
static_assert(sizeof(cyskalyr::Vec3) == 3 * sizeof(float), "Vec3 must be three packed floats");
static_assert(offsetof(SolverBody, invMass) == offsetof(SolverBody, v) + sizeof(cyskalyr::Vec3));
static_assert(offsetof(SolverBody, linearDampingFactor) == offsetof(SolverBody, w) + sizeof(cyskalyr::Vec3));
// dp and dtheta are only read: the fourth float (padding or the next member) is discarded.
static_assert(offsetof(SolverBody, dp) + 4 * sizeof(float) <= sizeof(SolverBody));
static_assert(offsetof(SolverBody, dtheta) + 4 * sizeof(float) <= sizeof(SolverBody));

alignas(16) constexpr float kZeroQuad[4] = {0.0f, 0.0f, 0.0f, 0.0f};

V4 loadV(const float (&a)[3][4]) noexcept {
    return {wide::load(a[0]), wide::load(a[1]), wide::load(a[2])};
}

void setLane(float (&a)[3][4], int lane, const cyskalyr::Vec3& v) noexcept {
    a[0][lane] = v.x;
    a[1][lane] = v.y;
    a[2][lane] = v.z;
}

/// Velocities of the bodies of four lanes (zero for an empty lane), plus the float stored after each vector.
struct VelocityLanes {
    V4 v;
    V4 w;
    F4 vNext;
    F4 wNext;
};

VelocityLanes gatherVelocities(const SolverBody* sb, const uint32_t (&idx)[4]) noexcept {
    const float* pv[4];
    const float* pw[4];
    for (int l = 0; l < 4; ++l) {
        if (idx[l] == kInvalidIndex) {
            pv[l] = pw[l] = kZeroQuad;
        } else {
            pv[l] = &sb[idx[l]].v.x;
            pw[l] = &sb[idx[l]].w.x;
        }
    }
    VelocityLanes r;
    wide::loadTransposed(pv[0], pv[1], pv[2], pv[3], r.v.x, r.v.y, r.v.z, r.vNext);
    wide::loadTransposed(pw[0], pw[1], pw[2], pw[3], r.w.x, r.w.y, r.w.z, r.wNext);
    return r;
}

void scatterVelocities(SolverBody* sb, const uint32_t (&idx)[4], const VelocityLanes& r) noexcept {
    float* pv[4];
    float* pw[4];
    for (int l = 0; l < 4; ++l) {
        pv[l] = idx[l] == kInvalidIndex ? nullptr : &sb[idx[l]].v.x;
        pw[l] = idx[l] == kInvalidIndex ? nullptr : &sb[idx[l]].w.x;
    }
    wide::storeTransposed(pv, r.v.x, r.v.y, r.v.z, r.vNext);
    wide::storeTransposed(pw, r.w.x, r.w.y, r.w.z, r.wNext);
}

/// A Vec3 member of the lanes' bodies (dp or dtheta), read only.
V4 gatherVec3(const SolverBody* sb, const uint32_t (&idx)[4], cyskalyr::Vec3 SolverBody::*field) noexcept {
    const float* p[4];
    for (int l = 0; l < 4; ++l) {
        p[l] = idx[l] == kInvalidIndex ? kZeroQuad : &(sb[idx[l]].*field).x;
    }
    V4 r;
    F4 unused;
    wide::loadTransposed(p[0], p[1], p[2], p[3], r.x, r.y, r.z, unused);
    return r;
}

// ---- Wide kernels (same steps as the scalar ones of SolverInternal.h, four constraints per call) -------------

void packBatch(WideContactBatch& bt, const ContactConstraint* cons, const SolverBody* sb) noexcept {
    uint32_t lanes[4];
    std::memcpy(lanes, bt.constraint, sizeof(lanes));
    std::memset(static_cast<void*>(&bt), 0, sizeof(bt));
    std::memcpy(bt.constraint, lanes, sizeof(lanes));
    for (int l = 0; l < 4; ++l) {
        if (lanes[l] == kInvalidIndex) {
            bt.bodyA[l] = kInvalidIndex;
            bt.bodyB[l] = kInvalidIndex;
            continue;
        }
        const ContactConstraint& cc = cons[lanes[l]];
        bt.bodyA[l] = static_cast<uint32_t>(cc.a - sb);
        bt.bodyB[l] = static_cast<uint32_t>(cc.b - sb);
        bt.invMassA[l] = cc.a->invMass;
        bt.invMassB[l] = cc.b->invMass;
        const cyskalyr::Mat3& iA = cc.a->invI;
        const cyskalyr::Mat3& iB = cc.b->invI;
        setLane(bt.normal, l, cc.normal);
        setLane(bt.tangent1, l, cc.tangent1);
        setLane(bt.tangent2, l, cc.tangent2);
        bt.friction[l] = cc.friction;
        bt.pointCount = (std::max)(bt.pointCount, cc.pointCount);
        for (uint32_t p = 0; p < cc.pointCount; ++p) {
            const ContactConstraint::Point& src = cc.points[p];
            WideContactPoint& pt = bt.points[p];
            const cyskalyr::Vec3 rnA = cyskalyr::cross(src.anchorA, cc.normal);
            const cyskalyr::Vec3 rnB = cyskalyr::cross(src.anchorB, cc.normal);
            const cyskalyr::Vec3 rt1A = cyskalyr::cross(src.anchorA, cc.tangent1);
            const cyskalyr::Vec3 rt1B = cyskalyr::cross(src.anchorB, cc.tangent1);
            const cyskalyr::Vec3 rt2A = cyskalyr::cross(src.anchorA, cc.tangent2);
            const cyskalyr::Vec3 rt2B = cyskalyr::cross(src.anchorB, cc.tangent2);
            setLane(pt.rnA, l, rnA);
            setLane(pt.rnB, l, rnB);
            setLane(pt.rt1A, l, rt1A);
            setLane(pt.rt1B, l, rt1B);
            setLane(pt.rt2A, l, rt2A);
            setLane(pt.rt2B, l, rt2B);
            setLane(pt.inA, l, iA * rnA);
            setLane(pt.inB, l, iB * rnB);
            setLane(pt.it1A, l, iA * rt1A);
            setLane(pt.it1B, l, iB * rt1B);
            setLane(pt.it2A, l, iA * rt2A);
            setLane(pt.it2B, l, iB * rt2B);
            pt.baseSeparation[l] = src.baseSeparation;
            pt.separation[l] = src.separation;
            pt.normalMass[l] = src.normalMass;
            pt.tangentMass1[l] = src.tangentMass1;
            pt.tangentMass2[l] = src.tangentMass2;
            pt.normalImpulse[l] = src.normalImpulse;
            pt.tangentImpulse1[l] = src.tangentImpulse1;
            pt.tangentImpulse2[l] = src.tangentImpulse2;
            pt.maxNormalImpulse[l] = src.maxNormalImpulse;
            pt.totalNormalImpulse[l] = src.totalNormalImpulse;
        }
    }
}

/// Copies the impulses back to the constraints (restitution and the manifold write-back read them there).
void unpackBatch(const WideContactBatch& bt, ContactConstraint* cons) noexcept {
    for (int l = 0; l < 4; ++l) {
        if (bt.constraint[l] == kInvalidIndex) continue;
        ContactConstraint& cc = cons[bt.constraint[l]];
        for (uint32_t p = 0; p < cc.pointCount; ++p) {
            const WideContactPoint& pt = bt.points[p];
            ContactConstraint::Point& dst = cc.points[p];
            dst.normalImpulse = pt.normalImpulse[l];
            dst.tangentImpulse1 = pt.tangentImpulse1[l];
            dst.tangentImpulse2 = pt.tangentImpulse2[l];
            dst.maxNormalImpulse = pt.maxNormalImpulse[l];
            dst.totalNormalImpulse = pt.totalNormalImpulse[l];
        }
    }
}

void warmStartBatch(const WideContactBatch& bt, SolverBody* sb) noexcept {
    VelocityLanes A = gatherVelocities(sb, bt.bodyA);
    VelocityLanes B = gatherVelocities(sb, bt.bodyB);
    const F4 mA = wide::load(bt.invMassA);
    const F4 mB = wide::load(bt.invMassB);
    const V4 n = loadV(bt.normal);
    const V4 t1 = loadV(bt.tangent1);
    const V4 t2 = loadV(bt.tangent2);
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        const WideContactPoint& pt = bt.points[p];
        const F4 jn = wide::load(pt.normalImpulse);
        const F4 jt1 = wide::load(pt.tangentImpulse1);
        const F4 jt2 = wide::load(pt.tangentImpulse2);
        const V4 P = (n * jn + t1 * jt1) + t2 * jt2;
        A.v = A.v - P * mA;
        A.w = A.w - ((loadV(pt.inA) * jn + loadV(pt.it1A) * jt1) + loadV(pt.it2A) * jt2);
        B.v = B.v + P * mB;
        B.w = B.w + ((loadV(pt.inB) * jn + loadV(pt.it1B) * jt1) + loadV(pt.it2B) * jt2);
    }
    scatterVelocities(sb, bt.bodyA, A);
    scatterVelocities(sb, bt.bodyB, B);
}

void solveBatch(WideContactBatch& bt, SolverBody* sb, bool useBias, const ContactSolveParams& prm) noexcept {
    VelocityLanes A = gatherVelocities(sb, bt.bodyA);
    VelocityLanes B = gatherVelocities(sb, bt.bodyB);
    const F4 mA = wide::load(bt.invMassA);
    const F4 mB = wide::load(bt.invMassB);
    const V4 n = loadV(bt.normal);
    const F4 zero = wide::zero();
    const F4 one = wide::splat(1.0f);
    const F4 invH = wide::splat(prm.invH);
    const F4 slop = wide::splat(prm.slop);
    const F4 minBias = wide::splat(-prm.maxPush);
    const F4 biasRate = wide::splat(prm.soft.biasRate);
    const F4 massScale = wide::splat(prm.soft.massScale);
    const F4 impulseScale = wide::splat(prm.soft.impulseScale);

    // 1. Non-penetration (TGS Soft, Box2D v3).
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = bt.points[p];
        const V4 rnA = loadV(pt.rnA);
        const V4 rnB = loadV(pt.rnB);
        const F4 s = wide::load(pt.separation);
        // Speculative points (s > 0) let the gap close within the substep, also during relaxation.
        const F4 speculative = wide::greater(s, zero);
        F4 bias;
        F4 mScale = one;
        F4 iScale = zero;
        if (useBias) {
            const F4 soft = wide::max(biasRate * wide::min(s + slop, zero), minBias);
            bias = wide::select(speculative, s * invH, soft);
            mScale = wide::select(speculative, one, massScale);
            iScale = wide::select(speculative, zero, impulseScale);
        } else {
            bias = wide::select(speculative, s * invH, zero);
        }
        // Normal relative velocity: n.(vB - vA) + wB.(rB x n) - wA.(rA x n).
        const F4 vn = (wide::dot(B.v - A.v, n) + wide::dot(B.w, rnB)) - wide::dot(A.w, rnA);
        const F4 jn = wide::load(pt.normalImpulse);
        const F4 impulse = (zero - (wide::load(pt.normalMass) * mScale) * (vn + bias)) - iScale * jn;
        const F4 newImpulse = wide::max(jn + impulse, zero);
        const F4 applied = newImpulse - jn;
        wide::store(pt.normalImpulse, newImpulse);
        wide::store(pt.maxNormalImpulse, wide::max(wide::load(pt.maxNormalImpulse), newImpulse));
        const V4 P = n * applied;
        A.v = A.v - P * mA;
        A.w = A.w - loadV(pt.inA) * applied;
        B.v = B.v + P * mB;
        B.w = B.w + loadV(pt.inB) * applied;
    }

    // 2. Coupled 2D Coulomb friction, always clamped (|jT| <= mu * jN).
    const V4 t1 = loadV(bt.tangent1);
    const V4 t2 = loadV(bt.tangent2);
    const F4 friction = wide::load(bt.friction);
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = bt.points[p];
        const V4 dv = B.v - A.v;
        const F4 vt1 = (wide::dot(dv, t1) + wide::dot(B.w, loadV(pt.rt1B))) - wide::dot(A.w, loadV(pt.rt1A));
        const F4 vt2 = (wide::dot(dv, t2) + wide::dot(B.w, loadV(pt.rt2B))) - wide::dot(A.w, loadV(pt.rt2A));
        const F4 jt1 = wide::load(pt.tangentImpulse1);
        const F4 jt2 = wide::load(pt.tangentImpulse2);
        F4 newT1 = jt1 - wide::load(pt.tangentMass1) * vt1;
        F4 newT2 = jt2 - wide::load(pt.tangentMass2) * vt2;
        const F4 maxF = friction * wide::load(pt.normalImpulse);
        const F4 magSq = newT1 * newT1 + newT2 * newT2;
        const F4 clamp = wide::greater(magSq, maxF * maxF);
        // magSq > maxF^2 >= 0 wherever the clamp applies; the other lanes divide by 1 (no NaN computed).
        const F4 safeMagSq = wide::select(wide::greater(magSq, zero), magSq, one);
        const F4 scale = maxF / wide::sqrt(safeMagSq);
        newT1 = wide::select(clamp, newT1 * scale, newT1);
        newT2 = wide::select(clamp, newT2 * scale, newT2);
        const F4 dT1 = newT1 - jt1;
        const F4 dT2 = newT2 - jt2;
        wide::store(pt.tangentImpulse1, newT1);
        wide::store(pt.tangentImpulse2, newT2);
        const V4 P = t1 * dT1 + t2 * dT2;
        A.v = A.v - P * mA;
        A.w = A.w - (loadV(pt.it1A) * dT1 + loadV(pt.it2A) * dT2);
        B.v = B.v + P * mB;
        B.w = B.w + (loadV(pt.it1B) * dT1 + loadV(pt.it2B) * dT2);
    }

    scatterVelocities(sb, bt.bodyA, A);
    scatterVelocities(sb, bt.bodyB, B);
}

void updateSeparationBatch(WideContactBatch& bt, const SolverBody* sb) noexcept {
    const V4 dpA = gatherVec3(sb, bt.bodyA, &SolverBody::dp);
    const V4 dpB = gatherVec3(sb, bt.bodyB, &SolverBody::dp);
    const V4 thA = gatherVec3(sb, bt.bodyA, &SolverBody::dtheta);
    const V4 thB = gatherVec3(sb, bt.bodyB, &SolverBody::dtheta);
    // n.(dpB - dpA + thB x rB - thA x rA) = n.(dpB - dpA) + thB.(rB x n) - thA.(rA x n)
    const F4 linear = wide::dot(dpB - dpA, loadV(bt.normal));
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = bt.points[p];
        const F4 angular = wide::dot(thB, loadV(pt.rnB)) - wide::dot(thA, loadV(pt.rnA));
        wide::store(pt.separation, (wide::load(pt.baseSeparation) + linear) + angular);
    }
}

void accumulateBatch(WideContactBatch& bt) noexcept {
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = bt.points[p];
        wide::store(pt.totalNormalImpulse, wide::load(pt.totalNormalImpulse) + wide::load(pt.normalImpulse));
    }
}

// ---- Staged execution -----------------------------------------------------------------------------------------

struct LargeIslandRun {
    TgsSoftSolver::LargeIslandState* state = nullptr;
    BodyStorage* bodies = nullptr;
    std::vector<ContactManifold>* manifolds = nullptr;
    const Island* island = nullptr;
    SolverBody* sb = nullptr;
    ContactConstraint* cons = nullptr;
    const uint32_t* bodyToLocal = nullptr;
    const SolverSettings* settings = nullptr;
    const SubstepConstraintHooks* hooks = nullptr;
    const IslandSolveContext* hookCtx = nullptr;
    ContactSolveParams prm;
    cyskalyr::Vec3 gravity = cyskalyr::Vec3::zero();
    float dt = 0.0f;
    float h = 0.0f;
    uint32_t nb = 0;
    uint32_t batchCount = 0;
    /// Joints coloured with the contacts (subset hooks); otherwise the island hooks run as single stages.
    bool colouredJoints = false;
};

/// Joints of the overflow colour, run before the overflow contacts in the same single block.
void runOverflowJoints(const LargeIslandRun& r, StageKind kind, bool useBias) {
    if (!r.colouredJoints) return;
    const TgsSoftSolver::LargeIslandState& s = *r.state;
    const uint32_t first = s.colorJointBegin[kMaxContactColors];
    const uint32_t count = s.colorJointBegin[kMaxContactColors + 1] - first;
    if (count == 0) return;
    const uint32_t* list = s.jointList.data() + first;
    if (kind == StageKind::WarmStartOverflow) {
        r.hooks->warmStartSubset(*r.hookCtx, list, count);
    } else if (kind == StageKind::SolveOverflow) {
        r.hooks->solveVelocitySubset(*r.hookCtx, list, count, useBias);
    }
}

/// Joints [first, last) of the coloured joint list for a stage's joint blocks.
void runJoints(const LargeIslandRun& r, const SolverStage& st, uint32_t first, uint32_t last) {
    const uint32_t* list = r.state->jointList.data() + first;
    const uint32_t count = last - first;
    switch (st.kind) {
    case StageKind::Prepare:
        r.hooks->prepareSubset(*r.hookCtx, list, count);
        break;
    case StageKind::WarmStartColor:
        r.hooks->warmStartSubset(*r.hookCtx, list, count);
        break;
    case StageKind::SolveColor:
        r.hooks->solveVelocitySubset(*r.hookCtx, list, count, st.useBias);
        break;
    case StageKind::UpdateSeparation:
        r.hooks->positionsUpdatedSubset(*r.hookCtx, list, count);
        break;
    case StageKind::WriteBack:
        r.hooks->finalizeSubset(*r.hookCtx, list, count);
        break;
    default:
        break;
    }
}

void prepareConstraint(const LargeIslandRun& r, uint32_t c) {
    const uint32_t mi = r.state->constraintManifold[c];
    prepareContactConstraint(r.cons[c], (*r.manifolds)[mi], mi, *r.bodies, r.sb, r.bodyToLocal, r.sb + r.nb + c,
                             r.settings->warmStarting);
}

/// Runs items [first, last) of a stage. Items are bodies, batches or constraints; for UpdateSeparation and
/// Accumulate, item batchCount stands for the overflow constraints.
void runItems(const LargeIslandRun& r, const SolverStage& st, uint32_t first, uint32_t last) {
    TgsSoftSolver::LargeIslandState& s = *r.state;
    SolverBody* const sb = r.sb;
    switch (st.kind) {
    case StageKind::Gather:
        for (uint32_t k = first; k < last; ++k) {
            const uint32_t idx = r.island->bodyIndices[k];
            r.bodies->sleeping[idx] = 0;
            gatherSolverBody(sb[k], *r.bodies, idx, r.gravity, r.h);
        }
        break;
    case StageKind::Prepare:
        for (uint32_t b = first; b < last; ++b) {
            if (b == r.batchCount) {
                for (uint32_t c : overflowOf(s)) prepareConstraint(r, c);
                continue;
            }
            WideContactBatch& bt = s.batches[b];
            for (uint32_t c : bt.constraint) {
                if (c != kInvalidIndex) prepareConstraint(r, c);
            }
            packBatch(bt, r.cons, sb);
        }
        break;
    case StageKind::HookPrepare:
        r.hooks->prepare(*r.hookCtx);
        break;
    case StageKind::IntegrateVelocity:
        for (uint32_t k = first; k < last; ++k) integrateVelocity(sb[k]);
        break;
    case StageKind::HookWarmStart:
        r.hooks->warmStart(*r.hookCtx);
        break;
    case StageKind::WarmStartColor:
        for (uint32_t b = first; b < last; ++b) warmStartBatch(s.batches[b], sb);
        break;
    case StageKind::WarmStartOverflow:
        runOverflowJoints(r, st.kind, false);
        if (r.settings->warmStarting) {
            for (uint32_t c : overflowOf(s)) warmStartContact(r.cons[c]);
        }
        break;
    case StageKind::HookSolve:
        r.hooks->solveVelocity(*r.hookCtx, st.useBias);
        break;
    case StageKind::SolveColor:
        for (uint32_t b = first; b < last; ++b) solveBatch(s.batches[b], sb, st.useBias, r.prm);
        break;
    case StageKind::SolveOverflow:
        runOverflowJoints(r, st.kind, st.useBias);
        for (uint32_t c : overflowOf(s)) solveContact(r.cons[c], st.useBias, r.prm);
        break;
    case StageKind::IntegratePosition:
        for (uint32_t k = first; k < last; ++k) integratePosition(sb[k], r.h);
        break;
    case StageKind::UpdateSeparation:
        for (uint32_t b = first; b < last; ++b) {
            if (b == r.batchCount) {
                for (uint32_t c : overflowOf(s)) updateContactSeparation(r.cons[c]);
            } else {
                updateSeparationBatch(s.batches[b], sb);
            }
        }
        break;
    case StageKind::HookPositions:
        r.hooks->positionsUpdated(*r.hookCtx);
        break;
    case StageKind::Accumulate:
        for (uint32_t b = first; b < last; ++b) {
            if (b == r.batchCount) {
                for (uint32_t c : overflowOf(s)) accumulateContactImpulse(r.cons[c]);
            } else {
                accumulateBatch(s.batches[b]);
            }
        }
        break;
    case StageKind::Unpack:
        for (uint32_t b = first; b < last; ++b) unpackBatch(s.batches[b], r.cons);
        break;
    case StageKind::RestituteColor:
        for (uint32_t b = first; b < last; ++b) {
            for (uint32_t c : s.batches[b].constraint) {
                if (c != kInvalidIndex) restituteContact(r.cons[c]);
            }
        }
        break;
    case StageKind::RestituteOverflow:
        for (uint32_t c : overflowOf(s)) restituteContact(r.cons[c]);
        break;
    case StageKind::HookFinalize:
        r.hooks->finalize(*r.hookCtx);
        break;
    case StageKind::WriteBack:
        for (uint32_t c = first; c < last; ++c) writeBackContact(r.cons[c], *r.manifolds);
        break;
    case StageKind::Scatter:
        for (uint32_t k = first; k < last; ++k) scatterSolverBody(sb[k], *r.bodies, r.island->bodyIndices[k]);
        break;
    case StageKind::Sleep:
        evaluateIslandSleep(*r.island, *r.bodies, *r.settings, r.dt);
        break;
    }
}

void runStages(const LargeIslandRun& r) {
    TgsSoftSolver::LargeIslandState& s = *r.state;
    const size_t stageCount = s.stages.size();
    for (size_t i = 0; i < stageCount; ++i) {
        const SolverStage& st = s.stages[i];
        StageSync& sync = s.sync[i];
        for (;;) {
            const uint32_t block = sync.claimed.fetch_add(1, std::memory_order_relaxed);
            if (block >= st.blockCount) break;
            if (!s.failed.load(std::memory_order_relaxed)) {
                try {
                    if (block < st.itemBlocks) {
                        const uint32_t first = st.begin + block * st.blockSize;
                        const uint32_t last = (std::min)(first + st.blockSize, st.begin + st.count);
                        runItems(r, st, first, last);
                    } else {
                        const uint32_t first = st.jointBegin + (block - st.itemBlocks) * st.jointBlockSize;
                        const uint32_t last = (std::min)(first + st.jointBlockSize, st.jointBegin + st.jointCount);
                        runJoints(r, st, first, last);
                    }
                } catch (...) {
                    bool expected = false;
                    if (s.failed.compare_exchange_strong(expected, true)) {
                        s.error = std::current_exception();
                    }
                }
            }
            sync.done.fetch_add(1, std::memory_order_release);
        }
        // Wait for the blocks other tasks claimed (they are running: a task that has not started claimed none).
        uint32_t spins = 0;
        while (sync.done.load(std::memory_order_acquire) < st.blockCount) {
            if (++spins < 256) {
                CYPHYS_SPIN_PAUSE();
            } else {
                std::this_thread::yield();
            }
        }
    }
}

} // namespace

void TgsSoftSolver::solveLargeIsland(
    BodyStorage& bodies,
    std::vector<ContactManifold>& manifolds,
    const Island& island,
    size_t islandIndex,
    const cyskalyr::Vec3& gravity,
    float dt,
    const SolverSettings& settings,
    const SubstepConstraintHooks* constraintHooks,
    const std::vector<std::pair<uint32_t, uint32_t>>* constraintPairs,
    LargeIslandState& s,
    IJobSystem* jobSystem) {
    CYI_SCOPE("Cyphys/Solver/largeIsland");
    if (island.bodyIndices.empty() || island.allSleeping) {
        return;
    }

    const uint32_t substeps = (std::max)(1u, settings.substeps);
    const float h = dt / static_cast<float>(substeps);
    const uint32_t nb = static_cast<uint32_t>(island.bodyIndices.size());
    SolverBody* const sb = solverBodies_.data() + islandBodyOffset_[islandIndex];
    ContactConstraint* const cons = contactConstraints_.data() + islandContactOffset_[islandIndex];

    // 1. Colouring (serial, island constraint order). Static and kinematic sides are per-constraint proxies and
    //    take no colour.
    const size_t islandManifolds = island.manifoldIndices.size();
    growScratch(s.constraintManifold, islandManifolds);
    growScratch(s.constraintColor, islandManifolds);
    growScratch(s.overflow, islandManifolds);
    growScratch(s.bodyColors, nb);
    for (uint32_t k = 0; k < nb; ++k) {
        bodyToLocal_[island.bodyIndices[k]] = k;
        s.bodyColors[k] = 0u;
    }
    // Joints first (island order), then contacts, in one greedy pass sharing the body colour masks: a colour's
    // joints and contacts touch disjoint dynamic bodies, so they run in the same stage.
    const bool hasJoints = constraintHooks != nullptr && !island.constraintIndices.empty();
    const bool colouredJoints = hasJoints && constraintHooks->subsetsSupported() && constraintPairs != nullptr;
    const uint32_t jointCount = colouredJoints ? static_cast<uint32_t>(island.constraintIndices.size()) : 0u;
    auto localOf = [&](uint32_t idx) noexcept -> uint32_t {
        if (bodies.motionType[idx] != MotionType::Dynamic) return kInvalidIndex;
        const uint32_t k = bodyToLocal_[idx];
        return (k < nb && island.bodyIndices[k] == idx) ? k : kInvalidIndex;
    };
    auto takeColor = [&s](uint32_t la, uint32_t lb) noexcept -> uint32_t {
        const uint32_t used = (la != kInvalidIndex ? s.bodyColors[la] : 0u) | (lb != kInvalidIndex ? s.bodyColors[lb] : 0u);
        if (used == 0xFFFFFFFFu) return kMaxContactColors;
        uint32_t color = 0;
        while ((used >> color) & 1u) ++color;
        if (la != kInvalidIndex) s.bodyColors[la] |= 1u << color;
        if (lb != kInvalidIndex) s.bodyColors[lb] |= 1u << color;
        return color;
    };
    uint32_t jointColorCount[kMaxContactColors + 1] = {};
    if (colouredJoints) {
        growScratch(s.jointList, jointCount);
        growScratch(s.jointColor, jointCount);
        for (uint32_t k = 0; k < jointCount; ++k) {
            const std::pair<uint32_t, uint32_t>& pr = (*constraintPairs)[island.constraintIndices[k]];
            const uint32_t color = takeColor(localOf(pr.first), localOf(pr.second));
            s.jointColor[k] = static_cast<uint8_t>(color);
            ++jointColorCount[color];
        }
        uint32_t begin = 0;
        uint32_t jointCursor[kMaxContactColors + 1];
        for (uint32_t c = 0; c <= kMaxContactColors; ++c) {
            s.colorJointBegin[c] = begin;
            jointCursor[c] = begin;
            begin += jointColorCount[c];
        }
        s.colorJointBegin[kMaxContactColors + 1] = begin;
        for (uint32_t k = 0; k < jointCount; ++k) {
            s.jointList[jointCursor[s.jointColor[k]]++] = island.constraintIndices[k];
        }
    } else {
        for (uint32_t& b : s.colorJointBegin) b = 0;
    }

    constexpr uint32_t kPointKinds = ContactManifold::kMaxPoints;
    uint32_t colorCount[kMaxContactColors + 1] = {};
    // Contacts of a colour are grouped by point count: a batch loops over the largest point count of its lanes.
    uint32_t colorPointCount[kMaxContactColors][kPointKinds] = {};
    uint32_t consCount = 0;
    bool anyRestitution = false;
    for (uint32_t mi : island.manifoldIndices) {
        const ContactManifold& m = manifolds[mi];
        if (!isSolvedContact(m, bodies)) continue;
        const bool dynA = bodies.motionType[m.indexA] == MotionType::Dynamic;
        const bool dynB = bodies.motionType[m.indexB] == MotionType::Dynamic;
        const uint32_t la = dynA ? bodyToLocal_[m.indexA] : kInvalidIndex;
        const uint32_t lb = dynB ? bodyToLocal_[m.indexB] : kInvalidIndex;
        const uint32_t color = takeColor(la, lb);
        s.constraintManifold[consCount] = mi;
        s.constraintColor[consCount] = static_cast<uint8_t>(color);
        ++colorCount[color];
        if (color < kMaxContactColors) ++colorPointCount[color][m.pointCount - 1u];
        anyRestitution = anyRestitution || m.restitution > 0.0f;
        ++consCount;
    }
    static_assert(kMaxContactColors == 32, "colour masks are 32 bits");

    // 2. Batches of four, colour by colour; inside a colour by point count, then in constraint order. Lanes of
    //    one colour are independent, so this placement changes the speed, not the result.
    uint32_t batchCount = 0;
    uint32_t cursor[kMaxContactColors][kPointKinds] = {};
    for (uint32_t c = 0; c < kMaxContactColors; ++c) {
        s.colorBatchBegin[c] = batchCount;
        uint32_t slot = batchCount * 4u;
        for (uint32_t k = 0; k < kPointKinds; ++k) {
            cursor[c][k] = slot;
            slot += colorPointCount[c][k];
        }
        batchCount += (colorCount[c] + 3u) / 4u;
    }
    s.colorBatchBegin[kMaxContactColors] = batchCount;
    growScratch(s.batches, static_cast<size_t>(batchCount));
    for (uint32_t b = 0; b < batchCount; ++b) {
        for (uint32_t& lane : s.batches[b].constraint) lane = kInvalidIndex;
    }
    uint32_t overflowCount = 0;
    for (uint32_t c = 0; c < consCount; ++c) {
        const uint32_t color = s.constraintColor[c];
        if (color == kMaxContactColors) {
            s.overflow[overflowCount++] = c;
            continue;
        }
        const uint32_t slot = cursor[color][manifolds[s.constraintManifold[c]].pointCount - 1u]++;
        s.batches[slot / 4u].constraint[slot % 4u] = c;
    }
    s.overflowCount = overflowCount;

    // 3. Stage list.
    const bool hookStages = hasJoints && !colouredJoints; // island hooks, one stage each
    const bool hasOverflow = overflowCount > 0;
    const bool hasJointOverflow = colouredJoints && jointColorCount[kMaxContactColors] > 0;
    s.stages.clear();
    auto add = [&s](StageKind kind, uint32_t begin, uint32_t count, uint32_t blockSize, bool useBias = false,
                    uint32_t jointBegin = 0, uint32_t jointCountInStage = 0) {
        if (count == 0 && jointCountInStage == 0) return;
        SolverStage st;
        st.kind = kind;
        st.useBias = useBias;
        st.begin = begin;
        st.count = count;
        st.blockSize = blockSize;
        st.jointBegin = jointBegin;
        st.jointCount = jointCountInStage;
        st.jointBlockSize = kJointBlock;
        st.itemBlocks = (count + blockSize - 1u) / blockSize;
        st.blockCount = st.itemBlocks + (jointCountInStage + kJointBlock - 1u) / kJointBlock;
        s.stages.push_back(st);
    };
    auto addSingle = [&add](StageKind kind, bool useBias = false) { add(kind, 0, 1, 1, useBias); };
    auto addColors = [&](StageKind colorKind, StageKind overflowKind, bool useBias, bool contacts, bool joints) {
        for (uint32_t c = 0; c < kMaxContactColors; ++c) {
            const uint32_t batches = contacts ? s.colorBatchBegin[c + 1] - s.colorBatchBegin[c] : 0u;
            const uint32_t jointsOfColor = joints ? s.colorJointBegin[c + 1] - s.colorJointBegin[c] : 0u;
            add(colorKind, s.colorBatchBegin[c], batches, kBatchBlock, useBias, s.colorJointBegin[c], jointsOfColor);
        }
        if ((contacts && hasOverflow) || (joints && hasJointOverflow)) addSingle(overflowKind, useBias);
    };
    const uint32_t batchItems = batchCount + (hasOverflow ? 1u : 0u);

    add(StageKind::Gather, 0, nb, kBodyBlock);
    add(StageKind::Prepare, 0, batchItems, kBatchBlock, false, 0, jointCount);
    if (hookStages && constraintHooks->prepare) addSingle(StageKind::HookPrepare);
    for (uint32_t sub = 0; sub < substeps; ++sub) {
        add(StageKind::IntegrateVelocity, 0, nb, kBodyBlock);
        if (hookStages && constraintHooks->warmStart) addSingle(StageKind::HookWarmStart);
        // Joints refresh their anchors here even without warm starting.
        addColors(StageKind::WarmStartColor, StageKind::WarmStartOverflow, false, settings.warmStarting, colouredJoints);
        for (uint32_t iter = 0; iter < settings.velocityIterations; ++iter) {
            if (hookStages && constraintHooks->solveVelocity) addSingle(StageKind::HookSolve, true);
            addColors(StageKind::SolveColor, StageKind::SolveOverflow, true, true, colouredJoints);
        }
        add(StageKind::IntegratePosition, 0, nb, kBodyBlock);
        add(StageKind::UpdateSeparation, 0, batchItems, kBatchBlock * 4u, false, 0, jointCount);
        if (hookStages && constraintHooks->positionsUpdated) addSingle(StageKind::HookPositions);
        for (uint32_t rel = 0; rel < settings.relaxationIterations; ++rel) {
            if (hookStages && constraintHooks->solveVelocity) addSingle(StageKind::HookSolve, false);
            addColors(StageKind::SolveColor, StageKind::SolveOverflow, false, true, colouredJoints);
        }
        add(StageKind::Accumulate, 0, batchItems, kBatchBlock * 4u);
    }
    add(StageKind::Unpack, 0, batchCount, kBatchBlock * 4u);
    if (anyRestitution) addColors(StageKind::RestituteColor, StageKind::RestituteOverflow, false, true, false);
    if (hookStages && constraintHooks->finalize) addSingle(StageKind::HookFinalize);
    add(StageKind::WriteBack, 0, consCount, kConstraintBlock, false, 0, jointCount);
    add(StageKind::Scatter, 0, nb, kBodyBlock);
    addSingle(StageKind::Sleep);

    if (s.syncCapacity < s.stages.size()) {
        s.syncCapacity = (std::max)(s.stages.size() * 2, size_t{256});
        s.sync = std::make_unique<StageSync[]>(s.syncCapacity);
    }
    for (size_t i = 0; i < s.stages.size(); ++i) {
        s.sync[i].claimed.store(0, std::memory_order_relaxed);
        s.sync[i].done.store(0, std::memory_order_relaxed);
    }
    s.failed.store(false, std::memory_order_relaxed);
    s.error = nullptr;

    // 4. Run: every task walks the whole stage list.
    const IslandSolveContext hookCtx{
        &island, &bodies, sb, bodyToLocal_.data(), &settings, dt, h, 1.0f / h, substeps, settings.warmStarting};
    LargeIslandRun run;
    run.state = &s;
    run.bodies = &bodies;
    run.manifolds = &manifolds;
    run.island = &island;
    run.sb = sb;
    run.cons = cons;
    run.bodyToLocal = bodyToLocal_.data();
    run.settings = &settings;
    run.hooks = constraintHooks;
    run.hookCtx = &hookCtx;
    run.prm = contactSolveParams(settings, h);
    run.gravity = gravity;
    run.dt = dt;
    run.h = h;
    run.nb = nb;
    run.batchCount = batchCount;
    run.colouredJoints = colouredJoints;

    const size_t tasks = jobSystem != nullptr ? jobSystem->workerCount() : 1;
    if (tasks <= 1) {
        runStages(run);
    } else {
        const LargeIslandRun* runPtr = &run;
        jobSystem->parallelFor(tasks, 1, [runPtr](size_t begin, size_t end, size_t) {
            for (size_t t = begin; t < end; ++t) runStages(*runPtr);
        });
    }
    if (s.failed.load(std::memory_order_acquire)) {
        std::rethrow_exception(s.error);
    }
}

} // namespace cyphys
