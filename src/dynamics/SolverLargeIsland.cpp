// Large-island solve: the contacts of one island are coloured so that no two contacts of a colour share a dynamic
// body, then solved colour after colour, the contacts of a colour in parallel and four at a time with SIMD
// (Box2D v3's graph colouring and wide contact solver, in 3D).
//
// Determinism. The colouring is a serial greedy pass in island constraint order, so colours and batches depend
// only on the island. Inside a stage every block touches its own data (bodies of one colour, items of one range),
// so the result does not depend on which thread runs which block, nor on the thread count. The wide kernels use
// CySkalyr's Vec3Wide and simd::Float4, where every lane has the bits of the scalar function.
//
// Scheduling. Every task runs the whole stage list: it claims blocks of the current stage with an atomic counter
// and, once none is left, waits until the blocks claimed by the other tasks are done. A task that has not started
// has claimed nothing, so a single task can always finish every stage alone: no deadlock whatever the job system
// runs concurrently.
#include <CyInsightLib/Macros.hpp>
#include <cyskalyr/linear/Vec3Wide.h>
#include "cyphys/dynamics/Solver.h"
#include "dynamics/SolverInternal.h"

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
// Four lanes of CySkalyr: every lane has the bits of the scalar function (cyskalyr/linear/Vec3Wide.h).
namespace simd = cyskalyr::simd;
using F4 = simd::Float4;
using V4 = cyskalyr::Vec3Wide;

/// The symmetric inverse inertia of four bodies.
struct S4 {
    F4 xx, yy, zz, xy, xz, yz;
};

/// m v with the operations of SymMat3 times a vector, four at a time.
V4 operator*(const S4& m, const V4& v) noexcept {
    return {
        (m.xx * v.x + m.xy * v.y) + m.xz * v.z,
        (m.xy * v.x + m.yy * v.y) + m.yz * v.z,
        (m.xz * v.x + m.yz * v.y) + m.zz * v.z,
    };
}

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
// dp and dtheta are only read: the fourth float (the next member) is discarded.
static_assert(offsetof(SolverBodyMotion, dp) + 4 * sizeof(float) <= sizeof(SolverBodyMotion));
static_assert(offsetof(SolverBodyMotion, dtheta) + 4 * sizeof(float) <= sizeof(SolverBodyMotion));

// The inverse inertia is read as two groups of four floats: xx yy zz xy, then xz yz and the two floats after them.
static_assert(offsetof(SymMat3, xy) == 3 * sizeof(float) && offsetof(SymMat3, xz) == 4 * sizeof(float));
static_assert(offsetof(SolverBody, invI) + offsetof(SymMat3, xz) + 4 * sizeof(float) <= sizeof(SolverBody));

/// What an empty lane reads: zero velocities, zero inverse mass, zero inverse inertia.
alignas(16) constexpr float kZeroQuad[4] = {0.0f, 0.0f, 0.0f, 0.0f};

V4 loadV(const float (&a)[3][4]) noexcept {
    return {simd::load4a(a[0]), simd::load4a(a[1]), simd::load4a(a[2])};
}

void setLane(float (&a)[3][4], int lane, const cyskalyr::Vec3& v) noexcept {
    a[0][lane] = v.x;
    a[1][lane] = v.y;
    a[2][lane] = v.z;
}

/// Velocities of the bodies of four lanes (zero for an empty lane), plus the float stored after each vector:
/// the inverse mass after v, the linear damping factor after w.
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
    simd::loadTransposed(pv[0], pv[1], pv[2], pv[3], r.v.x, r.v.y, r.v.z, r.vNext);
    simd::loadTransposed(pw[0], pw[1], pw[2], pw[3], r.w.x, r.w.y, r.w.z, r.wNext);
    return r;
}

void scatterVelocities(SolverBody* sb, const uint32_t (&idx)[4], const VelocityLanes& r) noexcept {
    float sink[4]; // what an empty lane writes
    float* pv[4];
    float* pw[4];
    for (int l = 0; l < 4; ++l) {
        pv[l] = idx[l] == kInvalidIndex ? sink : &sb[idx[l]].v.x;
        pw[l] = idx[l] == kInvalidIndex ? sink : &sb[idx[l]].w.x;
    }
    simd::storeTransposed(pv[0], pv[1], pv[2], pv[3], r.v.x, r.v.y, r.v.z, r.vNext);
    simd::storeTransposed(pw[0], pw[1], pw[2], pw[3], r.w.x, r.w.y, r.w.z, r.wNext);
}

/// A Vec3 member of the motions of the lanes' bodies (dp or dtheta), read only.
V4 gatherVec3(const SolverBodyMotion* mo, const uint32_t (&idx)[4], cyskalyr::Vec3 SolverBodyMotion::*field) noexcept {
    const float* p[4];
    for (int l = 0; l < 4; ++l) {
        p[l] = idx[l] == kInvalidIndex ? kZeroQuad : &(mo[idx[l]].*field).x;
    }
    V4 r;
    F4 unused;
    simd::loadTransposed(p[0], p[1], p[2], p[3], r.x, r.y, r.z, unused);
    return r;
}

/// Inverse inertia of the lanes' bodies (zero for an empty lane).
S4 gatherInertia(const SolverBody* sb, const uint32_t (&idx)[4]) noexcept {
    const float* p[4];
    const float* q[4];
    for (int l = 0; l < 4; ++l) {
        if (idx[l] == kInvalidIndex) {
            p[l] = q[l] = kZeroQuad;
        } else {
            p[l] = &sb[idx[l]].invI.xx;
            q[l] = &sb[idx[l]].invI.xz;
        }
    }
    S4 m;
    F4 unused0;
    F4 unused1;
    simd::loadTransposed(p[0], p[1], p[2], p[3], m.xx, m.yy, m.zz, m.xy);
    simd::loadTransposed(q[0], q[1], q[2], q[3], m.xz, m.yz, unused0, unused1);
    return m;
}

// ---- Wide kernels (same steps as the scalar ones of SolverInternal.h, four constraints per call) -------------

/// Inverse mass of the lanes' bodies (zero for an empty lane).
F4 gatherInvMass(const SolverBody* sb, const uint32_t (&idx)[4]) noexcept {
    float m[4];
    for (int l = 0; l < 4; ++l) m[l] = idx[l] == kInvalidIndex ? 0.0f : sb[idx[l]].invMass;
    return simd::load4(m);
}

/// An empty lane, and a point past a lane's point count.
const WideContactPrep kEmptyPrep{};

/// Lanes that have a point p.
simd::Mask4 lanesWithPoint(const WideContactPrep* const (&lane)[4], uint32_t p) noexcept {
    float has[4];
    for (int l = 0; l < 4; ++l) has[l] = p < lane[l]->pointCount ? 1.0f : 0.0f;
    return simd::cmpGt(simd::load4(has), simd::zero());
}

/// Fills a batch from its four prepared contacts. The effective masses are those of prepareContactConstraint,
/// four at a time: 1 / (mA + mB + (rA x u).invIA (rA x u) + (rB x u).invIB (rB x u)), 0 when that is not positive.
void packBatch(WideContactBatch& bt, WideContactPoint* pts, const WideContactPrep* prep, const SolverBody* sb) noexcept {
    const WideContactPrep* lane[4];
    for (int l = 0; l < 4; ++l) {
        lane[l] = bt.constraint[l] == kInvalidIndex ? &kEmptyPrep : &prep[bt.constraint[l]];
        const WideContactPrep& wp = *lane[l];
        bt.bodyA[l] = wp.bodyA;
        bt.bodyB[l] = wp.bodyB;
        cyskalyr::Vec3 tangent1 = cyskalyr::Vec3::zero();
        cyskalyr::Vec3 tangent2 = cyskalyr::Vec3::zero();
        if (wp.pointCount != 0) {
            const cyskalyr::OrthonormalBasis basis = cyskalyr::stableOrthonormalBasis(wp.normal);
            tangent1 = basis.tangent;
            tangent2 = basis.bitangent;
        }
        setLane(bt.normal, l, wp.normal);
        setLane(bt.tangent1, l, tangent1);
        setLane(bt.tangent2, l, tangent2);
        bt.friction[l] = wp.friction;
        bt.restitution[l] = wp.restitution;
        bt.restitutionThreshold[l] = wp.restitutionThreshold;
    }
    const S4 iA = gatherInertia(sb, bt.bodyA);
    const S4 iB = gatherInertia(sb, bt.bodyB);
    const F4 massSum = gatherInvMass(sb, bt.bodyA) + gatherInvMass(sb, bt.bodyB);
    const V4 n = loadV(bt.normal);
    const V4 t1 = loadV(bt.tangent1);
    const V4 t2 = loadV(bt.tangent2);
    const F4 zero = simd::zero();
    const F4 one = simd::splat(1.0f);
    const F4 smallest = simd::splat(1e-12f);
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = pts[p];
        for (int l = 0; l < 4; ++l) {
            const WideContactPrep::Point& src = p < lane[l]->pointCount ? lane[l]->points[p] : kEmptyPrep.points[0];
            setLane(pt.rA, l, src.rA);
            setLane(pt.rB, l, src.rB);
            pt.baseSeparation[l] = src.separation;
            pt.separation[l] = src.separation;
            pt.normalImpulse[l] = src.normalImpulse;
            pt.tangentImpulse1[l] = src.tangentImpulse1;
            pt.tangentImpulse2[l] = src.tangentImpulse2;
            pt.maxNormalImpulse[l] = 0.0f;
            pt.totalNormalImpulse[l] = 0.0f;
        }
        const simd::Mask4 hasPoint = lanesWithPoint(lane, p);
        const V4 rA = loadV(pt.rA);
        const V4 rB = loadV(pt.rB);
        auto effectiveMass = [&](const V4& axis) noexcept -> F4 {
            const V4 ruA = cross(rA, axis);
            const V4 ruB = cross(rB, axis);
            const F4 k = (massSum + dot(ruA, iA * ruA)) + dot(ruB, iB * ruB);
            return simd::select(simd::cmpGt(k, smallest) & hasPoint, one / k, zero);
        };
        simd::store4a(pt.normalMass, effectiveMass(n));
        simd::store4a(pt.tangentMass1, effectiveMass(t1));
        simd::store4a(pt.tangentMass2, effectiveMass(t2));
    }
}

/// Restitution of a batch after all substeps, with the steps of the scalar restituteContact: only the points that
/// were approaching faster than the threshold before the solve and received a normal impulse.
void restituteBatch(const WideContactBatch& bt, WideContactPoint* pts, const WideContactPrep* prep, SolverBody* sb) noexcept {
    const F4 zero = simd::zero();
    const F4 restitution = simd::load4a(bt.restitution);
    const simd::Mask4 bouncy = simd::cmpGt(restitution, zero);
    if (!simd::anyTrue(bouncy)) return;
    const WideContactPrep* lane[4];
    for (int l = 0; l < 4; ++l) {
        lane[l] = bt.constraint[l] == kInvalidIndex ? &kEmptyPrep : &prep[bt.constraint[l]];
    }
    VelocityLanes A = gatherVelocities(sb, bt.bodyA);
    VelocityLanes B = gatherVelocities(sb, bt.bodyB);
    const S4 iA = gatherInertia(sb, bt.bodyA);
    const S4 iB = gatherInertia(sb, bt.bodyB);
    const F4 mA = A.vNext; // the float after v is invMass
    const F4 mB = B.vNext;
    const V4 n = loadV(bt.normal);
    const F4 minusThreshold = -simd::load4a(bt.restitutionThreshold);
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = pts[p];
        float rel[4];
        for (int l = 0; l < 4; ++l) rel[l] = p < lane[l]->pointCount ? lane[l]->points[p].relativeVelocity : 0.0f;
        const F4 relativeVelocity = simd::load4(rel);
        const F4 jn = simd::load4a(pt.normalImpulse);
        const F4 maxImpulse = simd::load4a(pt.maxNormalImpulse);
        const simd::Mask4 active = (bouncy & lanesWithPoint(lane, p)) &
                                   (~simd::cmpGt(relativeVelocity, minusThreshold) & simd::cmpNe(maxImpulse, zero));
        const V4 rA = loadV(pt.rA);
        const V4 rB = loadV(pt.rB);
        const V4 dv = (B.v + cross(B.w, rB)) - (A.v + cross(A.w, rA));
        const F4 vn = dot(dv, n);
        const F4 impulse = (-simd::load4a(pt.normalMass)) * (vn + restitution * relativeVelocity);
        const F4 newImpulse = simd::select(active, (simd::max)(jn + impulse, zero), jn);
        const F4 applied = newImpulse - jn;
        simd::store4a(pt.normalImpulse, newImpulse);
        simd::store4a(pt.maxNormalImpulse, simd::select(active, (simd::max)(maxImpulse, newImpulse), maxImpulse));
        simd::store4a(pt.totalNormalImpulse,
                      simd::select(active, simd::load4a(pt.totalNormalImpulse) + applied, simd::load4a(pt.totalNormalImpulse)));
        const V4 P = n * applied;
        A.v = A.v - P * mA;
        A.w = A.w - iA * cross(rA, P);
        B.v = B.v + P * mB;
        B.w = B.w + iB * cross(rB, P);
    }
    scatterVelocities(sb, bt.bodyA, A);
    scatterVelocities(sb, bt.bodyB, B);
}

/// Writes one lane's accumulated impulses back to its manifold (warm starting and contact events).
void writeBackLane(const WideContactPrep& wp, const WideContactPoint* pts, uint32_t lane,
                   std::vector<ContactManifold>& manifolds) noexcept {
    ContactManifold& m = manifolds[wp.manifoldIdx];
    for (uint32_t p = 0; p < wp.pointCount; ++p) {
        const WideContactPoint& pt = pts[p];
        ContactPoint& cp = m.points[p];
        cp.normalImpulse = pt.normalImpulse[lane];
        cp.tangentImpulse1 = pt.tangentImpulse1[lane];
        cp.tangentImpulse2 = pt.tangentImpulse2[lane];
        cp.relativeVelocity = wp.points[p].relativeVelocity;
        cp.maxNormalImpulse = pt.maxNormalImpulse[lane];
        cp.totalNormalImpulse = pt.totalNormalImpulse[lane];
    }
}

void warmStartBatch(const WideContactBatch& bt, const WideContactPoint* pts, SolverBody* sb) noexcept {
    VelocityLanes A = gatherVelocities(sb, bt.bodyA);
    VelocityLanes B = gatherVelocities(sb, bt.bodyB);
    const S4 iA = gatherInertia(sb, bt.bodyA);
    const S4 iB = gatherInertia(sb, bt.bodyB);
    const F4 mA = A.vNext; // the float after v is invMass
    const F4 mB = B.vNext;
    const V4 n = loadV(bt.normal);
    const V4 t1 = loadV(bt.tangent1);
    const V4 t2 = loadV(bt.tangent2);
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        const WideContactPoint& pt = pts[p];
        const V4 rA = loadV(pt.rA);
        const V4 rB = loadV(pt.rB);
        const F4 jn = simd::load4a(pt.normalImpulse);
        const F4 jt1 = simd::load4a(pt.tangentImpulse1);
        const F4 jt2 = simd::load4a(pt.tangentImpulse2);
        const V4 P = (n * jn + t1 * jt1) + t2 * jt2;
        const V4 inA = iA * cross(rA, n);
        const V4 it1A = iA * cross(rA, t1);
        const V4 it2A = iA * cross(rA, t2);
        const V4 inB = iB * cross(rB, n);
        const V4 it1B = iB * cross(rB, t1);
        const V4 it2B = iB * cross(rB, t2);
        A.v = A.v - P * mA;
        A.w = A.w - ((inA * jn + it1A * jt1) + it2A * jt2);
        B.v = B.v + P * mB;
        B.w = B.w + ((inB * jn + it1B * jt1) + it2B * jt2);
    }
    scatterVelocities(sb, bt.bodyA, A);
    scatterVelocities(sb, bt.bodyB, B);
}

/// One solve sweep of a batch. updateSeparation: the bodies just moved, refresh the separations first.
/// accumulate: last sweep of the substep, add the normal impulses to the step totals.
void solveBatch(WideContactBatch& bt, WideContactPoint* pts, SolverBody* sb, const SolverBodyMotion* mo, bool useBias,
                bool updateSeparation, bool accumulate, const ContactSolveParams& prm) noexcept {
    VelocityLanes A = gatherVelocities(sb, bt.bodyA);
    VelocityLanes B = gatherVelocities(sb, bt.bodyB);
    const S4 iA = gatherInertia(sb, bt.bodyA);
    const S4 iB = gatherInertia(sb, bt.bodyB);
    const F4 mA = A.vNext; // the float after v is invMass
    const F4 mB = B.vNext;
    const V4 n = loadV(bt.normal);
    const F4 zero = simd::zero();
    const F4 one = simd::splat(1.0f);
    const F4 invH = simd::splat(prm.invH);
    const F4 slop = simd::splat(prm.slop);
    const F4 minBias = simd::splat(-prm.maxPush);
    const F4 biasRate = simd::splat(prm.soft.biasRate);
    const F4 massScale = simd::splat(prm.soft.massScale);
    const F4 impulseScale = simd::splat(prm.soft.impulseScale);

    V4 thA{zero, zero, zero};
    V4 thB{zero, zero, zero};
    F4 linear = zero;
    if (updateSeparation) {
        const V4 dpA = gatherVec3(mo, bt.bodyA, &SolverBodyMotion::dp);
        const V4 dpB = gatherVec3(mo, bt.bodyB, &SolverBodyMotion::dp);
        thA = gatherVec3(mo, bt.bodyA, &SolverBodyMotion::dtheta);
        thB = gatherVec3(mo, bt.bodyB, &SolverBodyMotion::dtheta);
        // n.(dpB - dpA + thB x rB - thA x rA) = n.(dpB - dpA) + thB.(rB x n) - thA.(rA x n)
        linear = dot(dpB - dpA, n);
    }

    // 1. Non-penetration (TGS Soft, Box2D v3).
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = pts[p];
        const V4 rnA = cross(loadV(pt.rA), n);
        const V4 rnB = cross(loadV(pt.rB), n);
        F4 s;
        if (updateSeparation) {
            const F4 angular = dot(thB, rnB) - dot(thA, rnA);
            s = (simd::load4a(pt.baseSeparation) + linear) + angular;
            simd::store4a(pt.separation, s);
        } else {
            s = simd::load4a(pt.separation);
        }
        // Speculative points (s > 0) let the gap close within the substep, also during relaxation.
        const simd::Mask4 speculative = simd::cmpGt(s, zero);
        F4 bias;
        F4 mScale = one;
        F4 iScale = zero;
        if (useBias) {
            const F4 soft = (simd::max)(biasRate * (simd::min)(s + slop, zero), minBias);
            bias = simd::select(speculative, s * invH, soft);
            mScale = simd::select(speculative, one, massScale);
            iScale = simd::select(speculative, zero, impulseScale);
        } else {
            bias = simd::select(speculative, s * invH, zero);
        }
        // Normal relative velocity: n.(vB - vA) + wB.(rB x n) - wA.(rA x n).
        const F4 vn = (dot(B.v - A.v, n) + dot(B.w, rnB)) - dot(A.w, rnA);
        const F4 jn = simd::load4a(pt.normalImpulse);
        const F4 impulse = (zero - (simd::load4a(pt.normalMass) * mScale) * (vn + bias)) - iScale * jn;
        const F4 newImpulse = (simd::max)(jn + impulse, zero);
        const F4 applied = newImpulse - jn;
        simd::store4a(pt.normalImpulse, newImpulse);
        simd::store4a(pt.maxNormalImpulse, (simd::max)(simd::load4a(pt.maxNormalImpulse), newImpulse));
        if (accumulate) {
            simd::store4a(pt.totalNormalImpulse, simd::load4a(pt.totalNormalImpulse) + newImpulse);
        }
        const V4 P = n * applied;
        A.v = A.v - P * mA;
        A.w = A.w - (iA * rnA) * applied;
        B.v = B.v + P * mB;
        B.w = B.w + (iB * rnB) * applied;
    }

    // 2. Coupled 2D Coulomb friction, always clamped (|jT| <= mu * jN).
    const V4 t1 = loadV(bt.tangent1);
    const V4 t2 = loadV(bt.tangent2);
    const F4 friction = simd::load4a(bt.friction);
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = pts[p];
        const V4 rA = loadV(pt.rA);
        const V4 rB = loadV(pt.rB);
        const V4 rt1A = cross(rA, t1);
        const V4 rt1B = cross(rB, t1);
        const V4 rt2A = cross(rA, t2);
        const V4 rt2B = cross(rB, t2);
        const V4 dv = B.v - A.v;
        const F4 vt1 = (dot(dv, t1) + dot(B.w, rt1B)) - dot(A.w, rt1A);
        const F4 vt2 = (dot(dv, t2) + dot(B.w, rt2B)) - dot(A.w, rt2A);
        const F4 jt1 = simd::load4a(pt.tangentImpulse1);
        const F4 jt2 = simd::load4a(pt.tangentImpulse2);
        F4 newT1 = jt1 - simd::load4a(pt.tangentMass1) * vt1;
        F4 newT2 = jt2 - simd::load4a(pt.tangentMass2) * vt2;
        const F4 maxF = friction * simd::load4a(pt.normalImpulse);
        const F4 magSq = newT1 * newT1 + newT2 * newT2;
        const simd::Mask4 clamp = simd::cmpGt(magSq, maxF * maxF);
        // magSq > maxF^2 >= 0 wherever the clamp applies; the other lanes divide by 1 (no NaN computed).
        const F4 safeMagSq = simd::select(simd::cmpGt(magSq, zero), magSq, one);
        const F4 scale = maxF / simd::sqrt(safeMagSq);
        newT1 = simd::select(clamp, newT1 * scale, newT1);
        newT2 = simd::select(clamp, newT2 * scale, newT2);
        const F4 dT1 = newT1 - jt1;
        const F4 dT2 = newT2 - jt2;
        simd::store4a(pt.tangentImpulse1, newT1);
        simd::store4a(pt.tangentImpulse2, newT2);
        const V4 P = t1 * dT1 + t2 * dT2;
        A.v = A.v - P * mA;
        A.w = A.w - ((iA * rt1A) * dT1 + (iA * rt2A) * dT2);
        B.v = B.v + P * mB;
        B.w = B.w + ((iB * rt1B) * dT1 + (iB * rt2B) * dT2);
    }

    scatterVelocities(sb, bt.bodyA, A);
    scatterVelocities(sb, bt.bodyB, B);
}

void updateSeparationBatch(const WideContactBatch& bt, WideContactPoint* pts, const SolverBodyMotion* mo) noexcept {
    const V4 dpA = gatherVec3(mo, bt.bodyA, &SolverBodyMotion::dp);
    const V4 dpB = gatherVec3(mo, bt.bodyB, &SolverBodyMotion::dp);
    const V4 thA = gatherVec3(mo, bt.bodyA, &SolverBodyMotion::dtheta);
    const V4 thB = gatherVec3(mo, bt.bodyB, &SolverBodyMotion::dtheta);
    const V4 n = loadV(bt.normal);
    // n.(dpB - dpA + thB x rB - thA x rA) = n.(dpB - dpA) + thB.(rB x n) - thA.(rA x n)
    const F4 linear = dot(dpB - dpA, n);
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = pts[p];
        const F4 angular = dot(thB, cross(loadV(pt.rB), n)) - dot(thA, cross(loadV(pt.rA), n));
        simd::store4a(pt.separation, (simd::load4a(pt.baseSeparation) + linear) + angular);
    }
}

void accumulateBatch(const WideContactBatch& bt, WideContactPoint* pts) noexcept {
    for (uint32_t p = 0; p < bt.pointCount; ++p) {
        WideContactPoint& pt = pts[p];
        simd::store4a(pt.totalNormalImpulse, simd::load4a(pt.totalNormalImpulse) + simd::load4a(pt.normalImpulse));
    }
}

// ---- Staged execution -----------------------------------------------------------------------------------------

struct LargeIslandRun {
    TgsSoftSolver::LargeIslandState* state = nullptr;
    BodyStorage* bodies = nullptr;
    std::vector<ContactManifold>* manifolds = nullptr;
    const Island* island = nullptr;
    SolverBody* sb = nullptr;
    SolverBodyMotion* mo = nullptr;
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

/// A coloured constraint goes to the wide solver, an overflow one to the scalar kernels.
void prepareConstraint(const LargeIslandRun& r, uint32_t c) {
    TgsSoftSolver::LargeIslandState& s = *r.state;
    const uint32_t mi = s.constraintManifold[c];
    if (s.constraintColor[c] == kMaxContactColors) {
        prepareContactConstraint(r.cons[c], (*r.manifolds)[mi], mi, *r.bodies, r.sb, r.mo, r.bodyToLocal,
                                 r.sb + r.nb + c, r.settings->warmStarting);
    } else {
        prepareWideContact(s.prep[c], (*r.manifolds)[mi], mi, *r.bodies, r.sb, r.mo, r.bodyToLocal, r.sb + r.nb + c,
                           r.settings->warmStarting);
    }
}

/// Runs items [first, last) of a stage. Items are bodies, batches or constraints; for the stand-alone
/// UpdateSeparation and Accumulate stages, item batchCount stands for the overflow constraints.
void runItems(const LargeIslandRun& r, const SolverStage& st, uint32_t first, uint32_t last) {
    TgsSoftSolver::LargeIslandState& s = *r.state;
    SolverBody* const sb = r.sb;
    SolverBodyMotion* const mo = r.mo;
    switch (st.kind) {
    case StageKind::Gather:
        for (uint32_t k = first; k < last; ++k) {
            const uint32_t idx = r.island->bodyIndices[k];
            r.bodies->sleeping[idx] = 0;
            gatherSolverBody(sb[k], mo[k], *r.bodies, idx, r.gravity, r.h);
        }
        break;
    case StageKind::Prepare:
        // Constraint order, not batch order: the manifolds are read and the prepared contacts written front to back.
        for (uint32_t c = first; c < last; ++c) prepareConstraint(r, c);
        break;
    case StageKind::Pack:
        for (uint32_t b = first; b < last; ++b) {
            WideContactBatch& bt = s.batches[b];
            packBatch(bt, s.points.data() + bt.pointBegin, s.prep.data(), sb);
        }
        break;
    case StageKind::HookPrepare:
        r.hooks->prepare(*r.hookCtx);
        break;
    case StageKind::IntegrateVelocity:
        for (uint32_t k = first; k < last; ++k) integrateVelocity(sb[k], mo[k]);
        break;
    case StageKind::HookWarmStart:
        r.hooks->warmStart(*r.hookCtx);
        break;
    case StageKind::WarmStartColor:
        for (uint32_t b = first; b < last; ++b) {
            warmStartBatch(s.batches[b], s.points.data() + s.batches[b].pointBegin, sb);
        }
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
        for (uint32_t b = first; b < last; ++b) {
            solveBatch(s.batches[b], s.points.data() + s.batches[b].pointBegin, sb, mo, st.useBias,
                       st.updateSeparation, st.accumulate, r.prm);
        }
        break;
    case StageKind::SolveOverflow:
        runOverflowJoints(r, st.kind, st.useBias);
        for (uint32_t c : overflowOf(s)) {
            if (st.updateSeparation) updateContactSeparation(r.cons[c], sb, mo);
            solveContact(r.cons[c], st.useBias, r.prm);
            if (st.accumulate) accumulateContactImpulse(r.cons[c]);
        }
        break;
    case StageKind::IntegratePosition:
        for (uint32_t k = first; k < last; ++k) integratePosition(sb[k], mo[k], r.h);
        break;
    case StageKind::MoveProxies:
        for (uint32_t c = first; c < last; ++c) {
            const uint32_t p = r.nb + c; // the proxy of constraint c, when one of its sides is not dynamic
            const bool used = s.constraintColor[c] == kMaxContactColors
                ? r.cons[c].a == sb + p || r.cons[c].b == sb + p
                : s.prep[c].bodyA == p || s.prep[c].bodyB == p;
            if (used) moveProxy(sb[p], mo[p], r.h);
        }
        break;
    case StageKind::UpdateSeparation:
        for (uint32_t b = first; b < last; ++b) {
            if (b == r.batchCount) {
                for (uint32_t c : overflowOf(s)) updateContactSeparation(r.cons[c], sb, mo);
            } else {
                updateSeparationBatch(s.batches[b], s.points.data() + s.batches[b].pointBegin, mo);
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
                accumulateBatch(s.batches[b], s.points.data() + s.batches[b].pointBegin);
            }
        }
        break;
    case StageKind::RestituteColor:
        for (uint32_t b = first; b < last; ++b) {
            restituteBatch(s.batches[b], s.points.data() + s.batches[b].pointBegin, s.prep.data(), sb);
        }
        break;
    case StageKind::RestituteOverflow:
        for (uint32_t c : overflowOf(s)) restituteContact(r.cons[c]);
        break;
    case StageKind::HookFinalize:
        r.hooks->finalize(*r.hookCtx);
        break;
    case StageKind::WriteBack:
        for (uint32_t c = first; c < last; ++c) {
            if (s.constraintColor[c] == kMaxContactColors) {
                writeBackContact(r.cons[c], *r.manifolds);
            } else {
                const uint32_t slot = s.constraintSlot[c];
                writeBackLane(s.prep[c], s.points.data() + s.batches[slot / 4u].pointBegin, slot % 4u, *r.manifolds);
            }
        }
        break;
    case StageKind::Scatter:
        for (uint32_t k = first; k < last; ++k) scatterSolverBody(sb[k], mo[k], *r.bodies, r.island->bodyIndices[k]);
        break;
    case StageKind::Sleep:
        evaluateIslandSleep(*r.island, *r.bodies, *r.settings, r.dt);
        break;
    }
}

/// Runs the blocks of stage i this task can claim, then waits for the blocks the other tasks claimed.
void runStage(const LargeIslandRun& r, size_t i) {
    TgsSoftSolver::LargeIslandState& s = *r.state;
    {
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

void runStages(const LargeIslandRun& r) {
    const size_t stageCount = r.state->stages.size();
    for (size_t i = 0; i < stageCount; ++i) {
        // One trace scope per kind of work (CYPHYS_TRACE): where a large island spends its step.
        const SolverStage& st = r.state->stages[i];
        switch (st.kind) {
        case StageKind::Prepare:
        case StageKind::HookPrepare: {
            CYI_SCOPE("Cyphys/Solver/stage/prepare");
            runStage(r, i);
            break;
        }
        case StageKind::Pack: {
            CYI_SCOPE("Cyphys/Solver/stage/pack");
            runStage(r, i);
            break;
        }
        case StageKind::WarmStartColor:
        case StageKind::WarmStartOverflow:
        case StageKind::HookWarmStart: {
            CYI_SCOPE("Cyphys/Solver/stage/warmStart");
            runStage(r, i);
            break;
        }
        case StageKind::SolveColor:
        case StageKind::SolveOverflow:
        case StageKind::HookSolve: {
            if (st.useBias) {
                CYI_SCOPE("Cyphys/Solver/stage/solve");
                runStage(r, i);
            } else {
                CYI_SCOPE("Cyphys/Solver/stage/relax");
                runStage(r, i);
            }
            break;
        }
        case StageKind::Gather:
        case StageKind::IntegrateVelocity:
        case StageKind::IntegratePosition:
        case StageKind::MoveProxies:
        case StageKind::Scatter:
        case StageKind::Sleep: {
            CYI_SCOPE("Cyphys/Solver/stage/bodies");
            runStage(r, i);
            break;
        }
        default: {
            CYI_SCOPE("Cyphys/Solver/stage/other");
            runStage(r, i);
            break;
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
    SolverBodyMotion* const mo = solverMotions_.data() + islandBodyOffset_[islandIndex];
    ContactConstraint* const cons = contactConstraints_.data() + islandContactOffset_[islandIndex];

    // 1. Colouring (serial, island constraint order). Static and kinematic sides are per-constraint proxies and
    //    take no colour.
    const size_t islandManifolds = island.manifoldIndices.size();
    growScratch(s.constraintManifold, islandManifolds);
    growScratch(s.constraintColor, islandManifolds);
    growScratch(s.constraintPoints, islandManifolds);
    growScratch(s.constraintSlot, islandManifolds);
    growScratch(s.prep, islandManifolds);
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
        s.constraintPoints[consCount] = m.pointCount;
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
        s.batches[b].pointCount = 0;
    }
    uint32_t overflowCount = 0;
    for (uint32_t c = 0; c < consCount; ++c) {
        const uint32_t color = s.constraintColor[c];
        if (color == kMaxContactColors) {
            s.overflow[overflowCount++] = c;
            continue;
        }
        const uint32_t points = s.constraintPoints[c];
        const uint32_t slot = cursor[color][points - 1u]++;
        s.constraintSlot[c] = slot;
        WideContactBatch& bt = s.batches[slot / 4u];
        bt.constraint[slot % 4u] = c;
        bt.pointCount = (std::max)(bt.pointCount, points);
    }
    s.overflowCount = overflowCount;
    // Points of the batches, one after the other: a batch owns as many as its largest lane.
    uint32_t pointTotal = 0;
    for (uint32_t b = 0; b < batchCount; ++b) {
        s.batches[b].pointBegin = pointTotal;
        pointTotal += s.batches[b].pointCount;
    }
    growScratch(s.points, static_cast<size_t>(pointTotal));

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
    auto addColors = [&](StageKind colorKind, StageKind overflowKind, bool useBias, bool contacts, bool joints,
                         bool updateSeparation = false, bool accumulate = false) {
        const size_t firstStage = s.stages.size();
        for (uint32_t c = 0; c < kMaxContactColors; ++c) {
            const uint32_t batches = contacts ? s.colorBatchBegin[c + 1] - s.colorBatchBegin[c] : 0u;
            const uint32_t jointsOfColor = joints ? s.colorJointBegin[c + 1] - s.colorJointBegin[c] : 0u;
            add(colorKind, s.colorBatchBegin[c], batches, kBatchBlock, useBias, s.colorJointBegin[c], jointsOfColor);
        }
        if ((contacts && hasOverflow) || (joints && hasJointOverflow)) addSingle(overflowKind, useBias);
        for (size_t i = firstStage; i < s.stages.size(); ++i) {
            s.stages[i].updateSeparation = updateSeparation;
            s.stages[i].accumulate = accumulate;
        }
    };
    // The separation update rides on the first relaxation sweep (the first one after the positions moved) and the
    // impulse totals on the last solve sweep of the substep: two sweeps over the contacts less per substep.
    const uint32_t solveSweeps = settings.velocityIterations + settings.relaxationIterations;
    const bool mergeSeparation = settings.relaxationIterations > 0;
    const bool mergeAccumulate = solveSweeps > 0;
    const uint32_t batchItems = batchCount + (hasOverflow ? 1u : 0u);

    add(StageKind::Gather, 0, nb, kBodyBlock);
    add(StageKind::Prepare, 0, consCount, kConstraintBlock, false, 0, jointCount);
    add(StageKind::Pack, 0, batchCount, kBatchBlock * 4u);
    if (hookStages && constraintHooks->prepare) addSingle(StageKind::HookPrepare);
    for (uint32_t sub = 0; sub < substeps; ++sub) {
        add(StageKind::IntegrateVelocity, 0, nb, kBodyBlock);
        if (hookStages && constraintHooks->warmStart) addSingle(StageKind::HookWarmStart);
        // Joints refresh their anchors here even without warm starting.
        addColors(StageKind::WarmStartColor, StageKind::WarmStartOverflow, false, settings.warmStarting, colouredJoints);
        for (uint32_t iter = 0; iter < settings.velocityIterations; ++iter) {
            if (hookStages && constraintHooks->solveVelocity) addSingle(StageKind::HookSolve, true);
            addColors(StageKind::SolveColor, StageKind::SolveOverflow, true, true, colouredJoints, false,
                      mergeAccumulate && settings.relaxationIterations == 0 && iter + 1 == settings.velocityIterations);
        }
        add(StageKind::IntegratePosition, 0, nb, kBodyBlock);
        add(StageKind::MoveProxies, 0, island.touchesMovingKinematic ? consCount : 0u, kConstraintBlock);
        add(StageKind::UpdateSeparation, 0, mergeSeparation ? 0u : batchItems, kBatchBlock * 4u, false, 0, jointCount);
        if (hookStages && constraintHooks->positionsUpdated) addSingle(StageKind::HookPositions);
        for (uint32_t rel = 0; rel < settings.relaxationIterations; ++rel) {
            if (hookStages && constraintHooks->solveVelocity) addSingle(StageKind::HookSolve, false);
            addColors(StageKind::SolveColor, StageKind::SolveOverflow, false, true, colouredJoints, rel == 0,
                      rel + 1 == settings.relaxationIterations);
        }
        if (!mergeAccumulate) add(StageKind::Accumulate, 0, batchItems, kBatchBlock * 4u);
    }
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
        &island, &bodies, sb, mo, bodyToLocal_.data(), &settings, dt, h, 1.0f / h, substeps, settings.warmStarting};
    LargeIslandRun run;
    run.state = &s;
    run.bodies = &bodies;
    run.manifolds = &manifolds;
    run.island = &island;
    run.sb = sb;
    run.mo = mo;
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
