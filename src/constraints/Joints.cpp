#include <CyInsightLib/Macros.hpp>
#include "cyphys/constraints/Joints.h"
#include "cyphys/world/PhysicsWorld.h"
#include "cyphys/world/SavedState.h"
#include "core/FpMode.h"

#include <algorithm>
#include <bit>
#include <cmath>

namespace cyphys {

namespace {

constexpr uint32_t kMotorRowMask = (7u << 6) | (7u << 15);

// Signed rotation vector of qFrameB relative to qFrameA, expressed in frame A's local axes.
cyskalyr::Vec3 computeRelativeAngles(const cyskalyr::Quat& qFrameA, const cyskalyr::Quat& qFrameB) noexcept {
    const cyskalyr::Quat qRel = fpm::normalizeOr(fpm::multiply(cyskalyr::conjugate(qFrameA), qFrameB), cyskalyr::Quat::identity(), 1e-6f);
    return cyskalyr::rotationVector(qRel); // shortest way
}

/// What component `i` of the rotation vector `v` (of a frame B in a frame A) follows of the speed B turns at, both in A:
/// its rate is that speed along the result. That is axis i of A for small angles only.
cyskalyr::Vec3 rotationVectorGradient(const cyskalyr::Vec3& v, int i) noexcept {
    cyskalyr::Vec3 axis = cyskalyr::Vec3::zero();
    axis[i] = 1.0f;
    const float squared = cyskalyr::lengthSquared(v);
    float k = 1.0f / 12.0f; // (1 - (t / 2) / tan(t / 2)) / t^2, for an angle t
    if (squared > 1e-2f) {
        const float half = 0.5f * cyskalyr::sqrt(squared);
        k = (1.0f - half * cyskalyr::cos(half) / cyskalyr::sin(half)) / squared;
    }
    const cyskalyr::Vec3 across = cyskalyr::cross(v, axis);
    return axis + across * 0.5f + cyskalyr::cross(v, across) * k;
}

/// How far axis `b` is from axis `a`, for the two rows that keep them together: a rotation about a x b, of the sine of
/// the angle, and beyond a quarter turn of more than one so that it still pulls the right way. It does not depend on how
/// far the bodies turned about the axis, as the components of the rotation vector do: they fade near half a turn, and
/// pull sideways.
cyskalyr::Vec3 axisError(const cyskalyr::Vec3& a, const cyskalyr::Vec3& b, const cyskalyr::Vec3& anyNormal) noexcept {
    const cyskalyr::Vec3 e = cyskalyr::cross(a, b);
    if (cyskalyr::dot(a, b) >= 0.0f) {
        return e;
    }
    const float s = cyskalyr::length(e);
    return (s > 1e-4f) ? e * ((2.0f - s) / s) : anyNormal * 2.0f;
}

// How much the two bodies answer an impulse on a row is an inverse mass on a linear row and an inverse inertia on an
// angular one, and the inertia of a gate or of a ship goes from 1e6 to beyond 1e12 kg.cm^2. A row is therefore dropped
// only when nothing answers it at all, never below a threshold with a unit; whether a block of rows can be inverted
// is judged against its own terms.
constexpr float kNoResponse = 1e-30f;

/// Least determinant of the two rows that hold the axis of a hinge, as a fraction of the product of its diagonal:
/// about the rounding error of that determinant. A bar held at mid turn gets there when it is some 5,000 times longer
/// than thick.
constexpr float kHingeSingular = 1e-7f;

/// Same thing for the three rows that hold an orientation, against the cube of the largest term. The two bending axes
/// of a bar answer (thickness / length)^2 less than its own axis, and both are in the determinant: with the 1e-10
/// that suits a mass matrix, a pole of 10 m and 2 cm across would be let go.
constexpr double kAngularBlockSingular = 1e-13;

inline float rowEffectiveMass(const SolverBody& A, const SolverBody& B, const cyskalyr::Vec3& n, const cyskalyr::Vec3& jA, const cyskalyr::Vec3& jB) noexcept {
    const float k = (A.invMass + B.invMass) * cyskalyr::dot(n, n) + cyskalyr::dot(jA, A.invI * jA) + cyskalyr::dot(jB, B.invI * jB);
    return (k > kNoResponse) ? (1.0f / k) : 0.0f;
}

inline void applyLinearImpulse(SolverBody& A, SolverBody& B, const cyskalyr::Vec3& rA, const cyskalyr::Vec3& rB, const cyskalyr::Vec3& P) noexcept {
    A.v -= P * A.invMass;
    A.w -= A.invI * cyskalyr::cross(rA, P);
    B.v += P * B.invMass;
    B.w += B.invI * cyskalyr::cross(rB, P);
}

inline void applyAngularImpulse(SolverBody& A, SolverBody& B, const cyskalyr::Vec3& L) noexcept {
    A.w -= A.invI * L;
    B.w += B.invI * L;
}

/// The matrix of v x (cross product with v).
inline cyskalyr::Mat3 skewMatrix(const cyskalyr::Vec3& v) noexcept {
    return cyskalyr::Mat3{{0.0f, v.z, -v.y}, {-v.z, 0.0f, v.x}, {v.y, -v.x, 0.0f}};
}

inline cyskalyr::Mat3 pointMatrix(const SolverBody& A, const SolverBody& B, const cyskalyr::Vec3& rA, const cyskalyr::Vec3& rB) noexcept {
    const float m = A.invMass + B.invMass;
    const cyskalyr::Mat3 sA = skewMatrix(rA);
    const cyskalyr::Mat3 sB = skewMatrix(rB);
    return cyskalyr::Mat3::fromScale(cyskalyr::Vec3{m, m, m}) - sA * A.invI.toMat3() * sA - sB * B.invI.toMat3() * sB;
}

} // namespace

JointManager::JointManager(PhysicsWorld& world) : world_(world) {
    SubstepConstraintHooks hooks{};
    hooks.prepare = [this](const IslandSolveContext& ctx) { prepareIsland(ctx); };
    hooks.warmStart = [this](const IslandSolveContext& ctx) { warmStartIsland(ctx); };
    hooks.solveVelocity = [this](const IslandSolveContext& ctx, bool useBias) { solveIslandVelocity(ctx, useBias); };
    hooks.positionsUpdated = [this](const IslandSolveContext& ctx) { refreshIsland(ctx); };
    hooks.finalize = [this](const IslandSolveContext& ctx) { finalizeIsland(ctx); };
    hooks.prepareSubset = [this](const IslandSolveContext& ctx, const uint32_t* c, uint32_t n) { prepareSubset(ctx, c, n); };
    hooks.warmStartSubset = [this](const IslandSolveContext& ctx, const uint32_t* c, uint32_t n) { warmStartSubset(ctx, c, n); };
    hooks.solveVelocitySubset = [this](const IslandSolveContext& ctx, const uint32_t* c, uint32_t n, bool useBias) {
        solveVelocitySubset(ctx, c, n, useBias);
    };
    hooks.positionsUpdatedSubset = [this](const IslandSolveContext& ctx, const uint32_t* c, uint32_t n) { refreshSubset(ctx, c, n); };
    hooks.finalizeSubset = [this](const IslandSolveContext& ctx, const uint32_t* c, uint32_t n) { finalizeSubset(ctx, c, n); };
    world_.setConstraintHooks(
        [this](std::vector<std::pair<uint32_t, uint32_t>>& pairs) { collectBodyPairs(pairs); },
        std::move(hooks));
}

JointManager::~JointManager() {
    // The world must outlive the manager (it holds hooks pointing at it): release exclusions and hooks.
    for (const JointSlot& s : slots_) {
        if (s.alive && s.exclusionAdded) {
            world_.removeCollisionExclusion(s.desc.bodyA, s.desc.bodyB);
        }
    }
    world_.setConstraintHooks({}, SubstepConstraintHooks{});
}

ConstraintId JointManager::createJoint(const JointDesc& desc) {
    if (!world_.isBodyValid(desc.bodyA) || !world_.isBodyValid(desc.bodyB) || desc.bodyA == desc.bodyB) {
        return ConstraintId::invalid();
    }

    uint32_t idx = kInvalidIndex;
    if (!freeSlots_.empty()) {
        idx = freeSlots_.back();
        freeSlots_.pop_back();
        slots_[idx].generation += 1;
        if (slots_[idx].generation == 0) slots_[idx].generation = 1;
    } else {
        idx = static_cast<uint32_t>(slots_.size());
        slots_.emplace_back();
        caches_.emplace_back();
    }

    auto& s = slots_[idx];
    s.desc = desc;
    s.desc.targetRelativeRotation = cyskalyr::normalizeOr(desc.targetRelativeRotation, cyskalyr::Quat::identity(), 1e-6f);
    s.alive = true;
    s.broken = false;
    s.orphaned = false;
    s.lastForce = 0.0f;
    s.lastTorque = 0.0f;
    s.exclusionAdded = !desc.collideConnected;
    if (s.exclusionAdded) {
        world_.addCollisionExclusion(desc.bodyA, desc.bodyB);
    }
    // Copied from a constant rather than assigned from JointCache{}: GCC 13.3 stops with an internal
    // compiler error (gimplify.cc:774) on that assignment in destroyJoint. Same bits either way.
    static const JointCache kFreshCache{};
    caches_[idx] = kFreshCache;
    ++activeCount_;

    wakeJointBodies(s);
    return ConstraintId{idx, s.generation};
}

bool JointManager::destroyJoint(ConstraintId id) {
    if (!isValid(id)) return false;
    JointSlot& s = slots_[id.index];
    if (s.exclusionAdded) {
        world_.removeCollisionExclusion(s.desc.bodyA, s.desc.bodyB);
        s.exclusionAdded = false;
    }
    // Removing a joint changes the forces on both bodies: a sleeping chandelier must fall.
    wakeJointBodies(s);
    s.alive = false;
    static const JointCache kFreshCache{};
    caches_[id.index] = kFreshCache;
    freeSlots_.push_back(id.index);
    if (activeCount_ > 0) --activeCount_;
    return true;
}

void JointManager::wakeJointBodies(const JointSlot& slot) {
    world_.wakeBody(slot.desc.bodyA);
    world_.wakeBody(slot.desc.bodyB);
}

bool JointManager::isValid(ConstraintId id) const noexcept {
    return id.valid() && id.index < slots_.size()
        && slots_[id.index].alive && slots_[id.index].generation == id.generation;
}

bool JointManager::isBroken(ConstraintId id) const noexcept {
    if (!isValid(id)) return true;
    return slots_[id.index].broken;
}

float JointManager::lastLinearForce(ConstraintId id) const noexcept {
    if (!isValid(id)) return 0.0f;
    return slots_[id.index].lastForce;
}

float JointManager::lastAngularTorque(ConstraintId id) const noexcept {
    if (!isValid(id)) return 0.0f;
    return slots_[id.index].lastTorque;
}

void JointManager::setMotorTargetVelocity(ConstraintId id, float targetVel) {
    if (!isValid(id)) return;
    slots_[id.index].desc.motorTargetVelocity = targetVel;
    wakeJointBodies(slots_[id.index]);
}

void JointManager::setAngularDriveTarget(ConstraintId id, const cyskalyr::Quat& targetRelRot) {
    if (!isValid(id)) return;
    slots_[id.index].desc.targetRelativeRotation = cyskalyr::normalizeOr(targetRelRot, cyskalyr::Quat::identity(), 1e-6f);
    wakeJointBodies(slots_[id.index]);
}

void JointManager::setAngularDriveEnabled(ConstraintId id, bool enabled) {
    if (!isValid(id)) return;
    slots_[id.index].desc.enableAngularDrive = enabled;
    wakeJointBodies(slots_[id.index]);
}

void JointManager::collectBodyPairs(std::vector<std::pair<uint32_t, uint32_t>>& outPairs) {
    outPairs.clear();
    activePairToSlot_.clear();
    for (uint32_t i = 0; i < static_cast<uint32_t>(slots_.size()); ++i) {
        auto& s = slots_[i];
        if (s.alive && s.broken && s.exclusionAdded) {
            // A broken joint no longer holds the pieces together: they must collide again. Released here
            // (serial phase of step) because breaks are detected inside the parallel island solve.
            world_.removeCollisionExclusion(s.desc.bodyA, s.desc.bodyB);
            s.exclusionAdded = false;
        }
        if (!s.alive || s.broken) continue;
        if (!world_.isBodyValid(s.desc.bodyA) || !world_.isBodyValid(s.desc.bodyB)) {
            if (!s.orphaned) {
                // What hung from the destroyed body must fall, even if it was asleep.
                s.orphaned = true;
                wakeJointBodies(s);
            }
            continue;
        }
        const auto& bodies = std::as_const(world_).bodies();
        const bool aMoves = bodies.motionType[s.desc.bodyA.index] == MotionType::Dynamic;
        const bool bMoves = bodies.motionType[s.desc.bodyB.index] == MotionType::Dynamic;
        if (aMoves != bMoves) {
            // What hangs from a body moved by hand must follow, even if it was asleep.
            const cyskalyr::WorldRigidTransform pose = world_.getBodyTransform(aMoves ? s.desc.bodyB : s.desc.bodyA);
            if (!(pose.translation == s.anchorPose.translation && pose.rotation == s.anchorPose.rotation)) {
                s.anchorPose = pose;
                if (bodies.sleeping[(aMoves ? s.desc.bodyA : s.desc.bodyB).index] != 0) {
                    wakeJointBodies(s);
                }
            }
        }
        outPairs.emplace_back(s.desc.bodyA.index, s.desc.bodyB.index);
        activePairToSlot_.push_back(i);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Island hooks. The island versions run every joint of the island in island order; the subset versions run the
// listed joints only. A joint touches only its own slot, cache and two bodies, so the large-island solver runs
// subsets of disjoint joints (one colour) concurrently; all calls for one joint stay ordered by the solver stages.

void JointManager::prepareIsland(const IslandSolveContext& ctx) {
    prepareSubset(ctx, ctx.island->constraintIndices.data(), static_cast<uint32_t>(ctx.island->constraintIndices.size()));
}

void JointManager::warmStartIsland(const IslandSolveContext& ctx) {
    warmStartSubset(ctx, ctx.island->constraintIndices.data(), static_cast<uint32_t>(ctx.island->constraintIndices.size()));
}

void JointManager::solveIslandVelocity(const IslandSolveContext& ctx, bool useBias) {
    solveVelocitySubset(ctx, ctx.island->constraintIndices.data(), static_cast<uint32_t>(ctx.island->constraintIndices.size()), useBias);
}

void JointManager::refreshIsland(const IslandSolveContext& ctx) {
    refreshSubset(ctx, ctx.island->constraintIndices.data(), static_cast<uint32_t>(ctx.island->constraintIndices.size()));
}

void JointManager::finalizeIsland(const IslandSolveContext& ctx) {
    finalizeSubset(ctx, ctx.island->constraintIndices.data(), static_cast<uint32_t>(ctx.island->constraintIndices.size()));
}

void JointManager::prepareSubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count) {
    CYI_SCOPE("Cyphys/Joints/prepare");
    for (uint32_t k = 0; k < count; ++k) {
        const uint32_t ci = constraints[k];
        if (ci >= activePairToSlot_.size()) continue;
        const uint32_t si = activePairToSlot_[ci];
        JointCache& cache = caches_[si];
        cache.prepared = false;
        cache.poseFresh = false;
        const JointSlot& s = slots_[si];
        if (!s.alive || s.broken) continue;
        prepareJoint(s, cache, ctx);
    }
}

void JointManager::warmStartSubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count) {
    for (uint32_t k = 0; k < count; ++k) {
        const uint32_t ci = constraints[k];
        if (ci >= activePairToSlot_.size()) continue;
        const uint32_t si = activePairToSlot_[ci];
        JointCache& cache = caches_[si];
        if (!cache.prepared) continue;
        // Poses only change in the position integration, which refreshSubset follows: from the second substep on
        // the cache is already that of the current poses, and computing it again would give the same values.
        if (!cache.poseFresh) {
            refreshJoint(slots_[si], cache);
        }
        if (ctx.warmStarting) {
            warmStartJoint(cache);
        }
    }
}

void JointManager::solveVelocitySubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count, bool useBias) {
    CYI_SCOPE("Cyphys/Joints/solve");
    for (uint32_t k = 0; k < count; ++k) {
        const uint32_t ci = constraints[k];
        if (ci >= activePairToSlot_.size()) continue;
        JointCache& cache = caches_[activePairToSlot_[ci]];
        if (!cache.prepared) continue;
        solveJoint(cache, ctx.invH, useBias);
    }
}

void JointManager::refreshSubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count) {
    for (uint32_t k = 0; k < count; ++k) {
        const uint32_t ci = constraints[k];
        if (ci >= activePairToSlot_.size()) continue;
        const uint32_t si = activePairToSlot_[ci];
        JointCache& cache = caches_[si];
        if (!cache.prepared) continue;
        // Called right after the biased iterations of a substep: record the substep load for break evaluation.
        accumulateJointLoad(cache, ctx.invH);
        moveJointProxy(cache, ctx.h);
        refreshJoint(slots_[si], cache);
        cache.poseFresh = true;
    }
}

/// The anchor of a kinematic body goes with the dynamic bodies, substep after substep; the body itself is moved after
/// the solve.
void JointManager::moveJointProxy(JointCache& cache, float h) noexcept {
    const SolverBody* const proxy = cache.motionA == &cache.proxyMotion ? cache.a
        : cache.motionB == &cache.proxyMotion                           ? cache.b
                                                                        : nullptr;
    if (proxy == nullptr) return;
    cache.proxyMotion.dp += proxy->v * h;
    if (cyskalyr::lengthSquared(proxy->w) > 0.0f) {
        cache.proxyMotion.dq = fpm::integrateRotation(cache.proxyMotion.dq, proxy->w, h);
    }
}

void JointManager::accumulateJointLoad(JointCache& cache, float invH) noexcept {
    cyskalyr::Vec3 lin = cache.pointImpulse;
    cyskalyr::Vec3 ang = cache.angImpulse + cache.driveFrame * cache.driveImpulse;
    for (uint32_t r = 0; r < kRowCount; ++r) {
        if ((cache.rowMask & (1u << r)) == 0) continue;
        const Row& row = cache.rows[r];
        if (r < kRowAng) {
            lin += row.n * row.impulse;
        } else {
            ang += row.jB * row.impulse;
        }
    }
    cache.maxForce = (cyskalyr::max)(cache.maxForce, cyskalyr::length(lin) * invH);
    cache.maxTorque = (cyskalyr::max)(cache.maxTorque, cyskalyr::length(ang) * invH);
}

void JointManager::finalizeSubset(const IslandSolveContext& ctx, const uint32_t* constraints, uint32_t count) {
    for (uint32_t k = 0; k < count; ++k) {
        const uint32_t ci = constraints[k];
        if (ci >= activePairToSlot_.size()) continue;
        const uint32_t si = activePairToSlot_[ci];
        JointCache& cache = caches_[si];
        if (!cache.prepared) continue;
        JointSlot& s = slots_[si];
        cache.prevH = ctx.h;
        s.lastForce = cache.maxForce;
        s.lastTorque = cache.maxTorque;
        if ((s.desc.breakForce > 0.0f && s.lastForce > s.desc.breakForce)
            || (s.desc.breakTorque > 0.0f && s.lastTorque > s.desc.breakTorque)) {
            s.broken = true;
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------

void JointManager::prepareJoint(const JointSlot& slot, JointCache& c, const IslandSolveContext& ctx) {
    const BodyStorage& bodies = *ctx.storage;
    const JointDesc& desc = slot.desc;
    const uint32_t iA = desc.bodyA.index;
    const uint32_t iB = desc.bodyB.index;
    if (!bodies.alive[iA] || !bodies.alive[iB]) return;

    const bool dynA = bodies.motionType[iA] == MotionType::Dynamic;
    const bool dynB = bodies.motionType[iB] == MotionType::Dynamic;
    if (!dynA && !dynB) return;

    auto bind = [&](uint32_t idx, bool dyn, SolverBody& proxy) -> SolverBody* {
        if (dyn) return ctx.bodies + ctx.bodyToLocal[idx];
        proxy = SolverBody{};
        proxy.v = bodies.linearVelocityAt(idx); // kinematic velocity, zero for static bodies
        proxy.w = bodies.angularVelocityAt(idx);
        return &proxy;
    };
    c.a = bind(iA, dynA, c.proxyA);
    c.b = bind(iB, dynB, c.proxyB);
    c.proxyMotion = SolverBodyMotion{};
    c.motionA = dynA ? ctx.motions + ctx.bodyToLocal[iA] : &c.proxyMotion;
    c.motionB = dynB ? ctx.motions + ctx.bodyToLocal[iB] : &c.proxyMotion;

    const cyskalyr::Quat qA = bodies.rotationAt(iA);
    const cyskalyr::Quat qB = bodies.rotationAt(iB);
    const cyskalyr::Vec3 comA = dynA ? bodies.localCom[iA] : cyskalyr::Vec3::zero();
    const cyskalyr::Vec3 comB = dynB ? bodies.localCom[iB] : cyskalyr::Vec3::zero();
    c.r0A = cyskalyr::rotate(qA, desc.localFrameA.translation - comA);
    c.r0B = cyskalyr::rotate(qB, desc.localFrameB.translation - comB);
    const cyskalyr::DVec3 centerA = bodies.positionAt(iA) + cyskalyr::DVec3(cyskalyr::rotate(qA, comA));
    const cyskalyr::DVec3 centerB = bodies.positionAt(iB) + cyskalyr::DVec3(cyskalyr::rotate(qB, comB));
    c.deltaCenter = cyskalyr::Vec3(centerB - centerA);
    c.qFA0 = cyskalyr::normalizeOr(qA * desc.localFrameA.rotation, cyskalyr::Quat::identity(), 1e-6f);
    c.qFB0 = cyskalyr::normalizeOr(qB * desc.localFrameB.rotation, cyskalyr::Quat::identity(), 1e-6f);
    c.sumInvI = c.a->invI.toMat3() + c.b->invI.toMat3();

    const float h = ctx.h;
    const float maxHertz = 0.25f * ctx.invH;
    const float hertz = (desc.stiffnessHertz > 0.0f) ? (cyskalyr::min)(desc.stiffnessHertz, maxHertz) : maxHertz;
    c.soft = makeSoftness(hertz, (cyskalyr::max)(desc.dampingRatio, 0.0f), h);

    // Active rows (depend on the description only).
    uint32_t mask = 0;
    c.type = desc.type;
    c.usePoint = false;
    c.angBlock = 0;
    auto setRow = [&](uint32_t r, RowKind kind, float target = 0.0f, float maxImpulse = 0.0f) {
        mask |= 1u << r;
        c.rows[r].kind = kind;
        c.rows[r].target = target;
        c.rows[r].maxImpulse = maxImpulse;
    };

    switch (desc.type) {
    case JointType::Point:
        c.usePoint = true;
        break;
    case JointType::Fixed:
        c.usePoint = true;
        c.angBlock = 3;
        break;
    case JointType::Distance:
        if (desc.minDistance >= desc.maxDistance - 1e-3f) { // cm
            setRow(kRowLin, RowKind::Equality);
        } else {
            setRow(kRowLin, RowKind::Lower);
            setRow(kRowLinUpper, RowKind::Lower);
        }
        break;
    case JointType::Hinge:
        c.usePoint = true;
        c.angBlock = 2;
        if (desc.enableLimits) {
            setRow(kRowAng, RowKind::Lower);
            setRow(kRowAngUpper, RowKind::Lower);
        }
        if (desc.enableMotor) {
            setRow(kRowAngMotor, RowKind::Motor, desc.motorTargetVelocity, (cyskalyr::max)(desc.maxMotorForceOrTorque, 0.0f) * h);
        } else if (desc.frictionTorque > 0.0f) {
            setRow(kRowAngMotor, RowKind::Motor, 0.0f, desc.frictionTorque * h);
        }
        break;
    case JointType::Slider:
        setRow(kRowLin + 1, RowKind::Equality);
        setRow(kRowLin + 2, RowKind::Equality);
        c.angBlock = 3;
        if (desc.enableLimits) {
            setRow(kRowLin, RowKind::Lower);
            setRow(kRowLinUpper, RowKind::Lower);
        }
        if (desc.enableMotor) {
            setRow(kRowLinMotor, RowKind::Motor, desc.motorTargetVelocity, (cyskalyr::max)(desc.maxMotorForceOrTorque, 0.0f) * h);
        }
        break;
    case JointType::ConeTwist:
        c.usePoint = true;
        setRow(kRowAng, RowKind::Lower);
        setRow(kRowAngUpper, RowKind::Lower);
        setRow(kRowSwing, RowKind::Lower);
        break;
    case JointType::SixDof:
        for (uint32_t ax = 0; ax < 3; ++ax) {
            const AxisLimitMotor& lin = desc.linearAxes[ax];
            if (lin.motion == AxisMotion::Locked) {
                setRow(kRowLin + ax, RowKind::Equality);
            } else {
                if (lin.motion == AxisMotion::Limited) {
                    setRow(kRowLin + ax, RowKind::Lower);
                    setRow(kRowLinUpper + ax, RowKind::Lower);
                }
                if (lin.enableMotor) {
                    setRow(kRowLinMotor + ax, RowKind::Motor, lin.motorTargetVelocity, (cyskalyr::max)(lin.maxMotorForceOrTorque, 0.0f) * h);
                }
            }
            const AxisLimitMotor& ang = desc.angularAxes[ax];
            if (ang.motion == AxisMotion::Locked) {
                setRow(kRowAng + ax, RowKind::Equality);
            } else {
                if (ang.motion == AxisMotion::Limited) {
                    setRow(kRowAng + ax, RowKind::Lower);
                    setRow(kRowAngUpper + ax, RowKind::Lower);
                }
                if (ang.enableMotor) {
                    setRow(kRowAngMotor + ax, RowKind::Motor, ang.motorTargetVelocity, (cyskalyr::max)(ang.maxMotorForceOrTorque, 0.0f) * h);
                }
            }
        }
        break;
    }

    const bool driven = desc.enableAngularDrive && desc.maxDriveTorque > 0.0f;
    c.useDrive = desc.type == JointType::ConeTwist && (driven || desc.frictionTorque > 0.0f);
    if (c.useDrive && !driven) { // friction: a drive toward no speed rather than toward a pose
        c.driveGamma = 0.0f;
        c.driveBiasCoeff = 0.0f;
        c.driveMaxImpulse = desc.frictionTorque * h;
    } else if (c.useDrive) {
        // Implicit spring-damper (soft constraint with stiffness k and damping c, Catto GDC 2011).
        const float k = (cyskalyr::max)(desc.driveStiffness, 0.0f);
        const float damp = (cyskalyr::max)(desc.driveDamping, 0.0f);
        const float g = h * (damp + h * k);
        c.driveGamma = (g > 0.0f) ? (1.0f / g) : 0.0f;
        c.driveBiasCoeff = h * k * c.driveGamma;
        c.driveMaxImpulse = desc.maxDriveTorque * h;
    }
    if (c.angBlock == 3) {
        c.angKinv = InertiaTensor::invert(c.sumInvI, kAngularBlockSingular);
    }

    // Warm start: rescale the accumulated impulses to the new substep length (impulse = force * h).
    const float ratio = (ctx.warmStarting && c.prevH > 0.0f) ? (h / c.prevH) : 0.0f;
    for (uint32_t r = 0; r < kRowCount; ++r) {
        Row& row = c.rows[r];
        if ((mask & (1u << r)) == 0) {
            row.impulse = 0.0f;
            continue;
        }
        row.impulse *= ratio;
        if (row.kind == RowKind::Motor) {
            row.impulse = cyskalyr::clamp(row.impulse, -row.maxImpulse, row.maxImpulse);
        }
    }
    c.rowMask = mask;
    c.pointImpulse = c.usePoint ? c.pointImpulse * ratio : cyskalyr::Vec3::zero();
    c.angImpulse = (c.angBlock != 0) ? c.angImpulse * ratio : cyskalyr::Vec3::zero();
    if (c.useDrive) {
        c.driveImpulse = c.driveImpulse * ratio;
        c.driveImpulse = cyskalyr::Vec3{
            cyskalyr::clamp(c.driveImpulse.x, -c.driveMaxImpulse, c.driveMaxImpulse),
            cyskalyr::clamp(c.driveImpulse.y, -c.driveMaxImpulse, c.driveMaxImpulse),
            cyskalyr::clamp(c.driveImpulse.z, -c.driveMaxImpulse, c.driveMaxImpulse),
        };
    } else {
        c.driveImpulse = cyskalyr::Vec3::zero();
    }
    c.maxForce = 0.0f;
    c.maxTorque = 0.0f;
    c.prepared = true;
}

void JointManager::refreshJoint(const JointSlot& slot, JointCache& c) const noexcept {
    const JointDesc& desc = slot.desc;
    const SolverBody& A = *c.a;
    const SolverBody& B = *c.b;
    const SolverBodyMotion& motionA = *c.motionA;
    const SolverBodyMotion& motionB = *c.motionB;

    c.rA = fpm::rotate(motionA.dq, c.r0A);
    c.rB = fpm::rotate(motionB.dq, c.r0B);
    c.d = c.deltaCenter + (motionB.dp - motionA.dp) + (c.rB - c.rA);

    if (c.usePoint) {
        c.pointKinv = InertiaTensor::invert(pointMatrix(A, B, c.rA, c.rB));
    }

    // Linear row with the exact prismatic Jacobian: Cdot = n·(vB - vA) + (rB x n)·wB - ((rA + d) x n)·wA.
    auto setLinRow = [&](uint32_t r, const cyskalyr::Vec3& axis, float C, float sign) noexcept {
        Row& row = c.rows[r];
        row.n = axis * sign;
        row.jA = cyskalyr::cross(c.rA + c.d, axis) * sign;
        row.jB = cyskalyr::cross(c.rB, axis) * sign;
        row.C = C;
        row.mass = rowEffectiveMass(A, B, row.n, row.jA, row.jB);
    };
    auto setAngRow = [&](uint32_t r, const cyskalyr::Vec3& axis, float C, float sign) noexcept {
        Row& row = c.rows[r];
        row.n = cyskalyr::Vec3::zero();
        row.jA = axis * sign;
        row.jB = axis * sign;
        row.C = C;
        row.mass = rowEffectiveMass(A, B, row.n, row.jA, row.jB);
    };
    auto has = [&](uint32_t r) noexcept { return (c.rowMask & (1u << r)) != 0; };

    if (c.type == JointType::Point) {
        return;
    }
    if (c.type == JointType::Distance) {
        const float len = cyskalyr::length(c.d);
        const cyskalyr::Vec3 u = (len > kLengthEpsilon) ? (c.d * (1.0f / len)) : cyskalyr::Vec3::unitZ();
        if (has(kRowLinUpper)) {
            setLinRow(kRowLin, u, len - desc.minDistance, 1.0f);
            setLinRow(kRowLinUpper, u, desc.maxDistance - len, -1.0f);
        } else {
            setLinRow(kRowLin, u, len - desc.maxDistance, 1.0f);
        }
        return;
    }

    const cyskalyr::Quat qFA = fpm::normalizeOr(fpm::multiply(motionA.dq, c.qFA0), cyskalyr::Quat::identity(), 1e-6f);
    const cyskalyr::Quat qFB = fpm::normalizeOr(fpm::multiply(motionB.dq, c.qFB0), cyskalyr::Quat::identity(), 1e-6f);
    c.frameA = cyskalyr::Mat3::fromQuat(qFA);
    const cyskalyr::Vec3 angles = computeRelativeAngles(qFA, qFB);

    switch (c.type) {
    case JointType::Fixed:
        c.angC = c.frameA * angles;
        break;
    case JointType::Hinge: {
        const cyskalyr::Vec3 b1 = c.frameA.c1;
        const cyskalyr::Vec3 b2 = c.frameA.c2;
        const cyskalyr::Vec3 Ib1 = c.sumInvI * b1;
        const cyskalyr::Vec3 Ib2 = c.sumInvI * b2;
        const float k11 = cyskalyr::dot(b1, Ib1);
        const float k12 = cyskalyr::dot(b1, Ib2);
        const float k22 = cyskalyr::dot(b2, Ib2);
        const float det = k11 * k22 - k12 * k12;
        const float invDet = (det > kHingeSingular * (k11 * k22)) ? (1.0f / det) : 0.0f;
        c.hingeK[0] = k22 * invDet;
        c.hingeK[1] = -k12 * invDet;
        c.hingeK[2] = k11 * invDet;
        const cyskalyr::Vec3 axis = c.frameA.c0;
        // The impulse is kept in world coordinates, and the axis has turned since: no row would ever take back what now
        // lies along it, and the bodies would be driven about the axis they are free to turn about.
        c.angImpulse -= axis * cyskalyr::dot(c.angImpulse, axis);
        const cyskalyr::Vec3 error = axisError(axis, fpm::rotate(qFB, cyskalyr::Vec3::unitX()), b1);
        c.angC = cyskalyr::Vec3{cyskalyr::dot(error, b1), cyskalyr::dot(error, b2), 0.0f};
        if (has(kRowAng)) {
            setAngRow(kRowAng, axis, angles.x - desc.lowerLimit, 1.0f);
            setAngRow(kRowAngUpper, axis, desc.upperLimit - angles.x, -1.0f);
        }
        if (has(kRowAngMotor)) {
            setAngRow(kRowAngMotor, axis, 0.0f, 1.0f);
        }
        break;
    }
    case JointType::Slider: {
        setLinRow(kRowLin + 1, c.frameA.c1, cyskalyr::dot(c.d, c.frameA.c1), 1.0f);
        setLinRow(kRowLin + 2, c.frameA.c2, cyskalyr::dot(c.d, c.frameA.c2), 1.0f);
        c.angC = c.frameA * angles;
        const cyskalyr::Vec3 axis = c.frameA.c0;
        const float slide = cyskalyr::dot(c.d, axis);
        if (has(kRowLinUpper)) {
            setLinRow(kRowLin, axis, slide - desc.lowerLimit, 1.0f);
            setLinRow(kRowLinUpper, axis, desc.upperLimit - slide, -1.0f);
        }
        if (has(kRowLinMotor)) {
            setLinRow(kRowLinMotor, axis, 0.0f, 1.0f);
        }
        break;
    }
    case JointType::ConeTwist: {
        cyskalyr::Quat qRel = fpm::normalizeOr(fpm::multiply(cyskalyr::conjugate(qFA), qFB), cyskalyr::Quat::identity(), 1e-6f);
        if (qRel.w < 0.0f) qRel = -qRel;
        const cyskalyr::SwingTwist parts = cyskalyr::swingTwist(qRel, cyskalyr::Vec3::unitX());
        const cyskalyr::Quat qSwing = parts.swing;
        cyskalyr::Quat qTwist = parts.twist;
        if (qTwist.w < 0.0f) qTwist = -qTwist;
        const float twist = 2.0f * fpm::atan2(qTwist.x, qTwist.w);
        // A limit must push about the axis its angle turns about, or it gives energy to what leans on it: a limb held
        // by two limits would swing for ever. The twist turns about the axis halfway between that of A and that of B,
        // 1 / cos(swing / 2) times faster than the bodies: the angle left is measured about that axis too. With the two
        // axes opposite there is no twist.
        const cyskalyr::Vec3 halfway = c.frameA.c0 + fpm::rotate(qFB, cyskalyr::Vec3::unitX());
        const float cosine = 0.5f * cyskalyr::length(halfway);
        const cyskalyr::Vec3 twistAxis = cosine > 1e-3f ? halfway * (0.5f / cosine) : cyskalyr::Vec3::zero();
        setAngRow(kRowAng, twistAxis, (twist - desc.twistLowerLimit) * cosine, 1.0f);
        setAngRow(kRowAngUpper, twistAxis, (desc.twistUpperLimit - twist) * cosine, -1.0f);

        // Elliptical swing cone, one inequality row: 1 - e > 0 with e^2 = (y / limY)^2 + (z / limZ)^2.
        const cyskalyr::Vec3 swing = computeRelativeAngles(cyskalyr::Quat::identity(), qSwing);
        const float sy = swing.y;
        const float sz = swing.z;
        const float r = cyskalyr::sqrt(sy * sy + sz * sz);
        Row& swingRow = c.rows[kRowSwing];
        if (r > 1e-4f) {
            const float limY = (cyskalyr::max)(desc.swingLimitY, 1e-3f);
            const float limZ = (cyskalyr::max)(desc.swingLimitZ, 1e-3f);
            const float e = cyskalyr::sqrt((sy / limY) * (sy / limY) + (sz / limZ) * (sz / limZ));
            const float uy = sy / r;
            const float uz = sz / r;
            // How e grows with the swing, along it and across it. Across, the swing changes direction: that is no turn
            // about an axis of A, and round cones do not have any.
            const float gy = sy / (limY * limY * e);
            const float gz = sz / (limZ * limZ * e);
            const float along = gy * uy + gz * uz;
            const float across = gz * uy - gy * uz;
            const float sinHalf = cyskalyr::sqrt(qSwing.y * qSwing.y + qSwing.z * qSwing.z);
            const float cosHalf = (cyskalyr::max)(qSwing.w, 1e-3f);
            const float sideways = across * r * (cosHalf * cosHalf - sinHalf * sinHalf) / (2.0f * sinHalf * cosHalf); // r / tan(r)
            const cyskalyr::Vec3 gradient{across * r, along * uy - sideways * uz, along * uz + sideways * uy};
            const float invLength = 1.0f / cyskalyr::length(gradient);
            setAngRow(kRowSwing, c.frameA * (gradient * invLength), (1.0f - e) * invLength, -1.0f); // C in radians
        } else {
            swingRow.n = swingRow.jA = swingRow.jB = cyskalyr::Vec3::zero();
            swingRow.mass = 0.0f;
            swingRow.C = 1.0f;
        }

        if (c.useDrive) {
            const cyskalyr::Quat qTarget = fpm::normalizeOr(fpm::multiply(qFA, desc.targetRelativeRotation), cyskalyr::Quat::identity(), 1e-6f);
            c.driveFrame = cyskalyr::Mat3::fromQuat(qTarget);
            const cyskalyr::Vec3 err = computeRelativeAngles(qTarget, qFB);
            for (int ax = 0; ax < 3; ++ax) {
                const cyskalyr::Vec3 axis = c.driveFrame[ax];
                const float k = cyskalyr::dot(axis, c.sumInvI * axis) + c.driveGamma;
                c.driveMass[ax] = (k > kNoResponse) ? (1.0f / k) : 0.0f;
                c.driveBias[ax] = err[ax] * c.driveBiasCoeff;
            }
        }
        break;
    }
    case JointType::SixDof: {
        // Two axes locked and one not: a hinge about that one.
        cyskalyr::Vec3 lockedAngles = angles;
        int turning = -1;
        int turningCount = 0;
        for (int ax = 0; ax < 3; ++ax) {
            if (desc.angularAxes[ax].motion != AxisMotion::Locked) {
                turning = ax;
                ++turningCount;
            }
        }
        if (turningCount == 1) {
            const cyskalyr::Vec3 error = axisError(c.frameA[turning], cyskalyr::Mat3::fromQuat(qFB)[turning], c.frameA[(turning + 1) % 3]);
            lockedAngles = {cyskalyr::dot(error, c.frameA.c0), cyskalyr::dot(error, c.frameA.c1), cyskalyr::dot(error, c.frameA.c2)};
        }
        for (uint32_t ax = 0; ax < 3; ++ax) {
            const cyskalyr::Vec3 axis = c.frameA[static_cast<int>(ax)];
            const AxisLimitMotor& lin = desc.linearAxes[ax];
            const float linPos = cyskalyr::dot(c.d, axis);
            if (has(kRowLin + ax)) {
                if (lin.motion == AxisMotion::Locked) {
                    setLinRow(kRowLin + ax, axis, linPos, 1.0f);
                } else {
                    setLinRow(kRowLin + ax, axis, linPos - lin.lowerLimit, 1.0f);
                    setLinRow(kRowLinUpper + ax, axis, lin.upperLimit - linPos, -1.0f);
                }
            }
            if (has(kRowLinMotor + ax)) {
                setLinRow(kRowLinMotor + ax, axis, 0.0f, 1.0f);
            }
            const AxisLimitMotor& ang = desc.angularAxes[ax];
            const float angPos = angles[static_cast<int>(ax)];
            // With two or three axes that turn, the angles are far from turning about the axes of A: see ConeTwist.
            const cyskalyr::Vec3 angAxis = turningCount > 1 ? c.frameA * rotationVectorGradient(angles, static_cast<int>(ax)) : axis;
            if (has(kRowAng + ax)) {
                if (ang.motion == AxisMotion::Locked) {
                    setAngRow(kRowAng + ax, angAxis, lockedAngles[static_cast<int>(ax)], 1.0f);
                } else {
                    setAngRow(kRowAng + ax, angAxis, angPos - ang.lowerLimit, 1.0f);
                    setAngRow(kRowAngUpper + ax, angAxis, ang.upperLimit - angPos, -1.0f);
                }
            }
            if (has(kRowAngMotor + ax)) {
                setAngRow(kRowAngMotor + ax, axis, 0.0f, 1.0f);
            }
        }
        break;
    }
    default:
        break;
    }
}

void JointManager::warmStartJoint(JointCache& c) noexcept {
    SolverBody& A = *c.a;
    SolverBody& B = *c.b;
    if (c.usePoint) {
        applyLinearImpulse(A, B, c.rA, c.rB, c.pointImpulse);
    }
    if (c.angBlock != 0) {
        applyAngularImpulse(A, B, c.angImpulse);
    }
    if (c.useDrive) {
        applyAngularImpulse(A, B, c.driveFrame * c.driveImpulse);
    }
    for (uint32_t r = 0; r < kRowCount; ++r) {
        if ((c.rowMask & (1u << r)) == 0) continue;
        const Row& row = c.rows[r];
        if (row.impulse == 0.0f) continue;
        A.v -= row.n * (A.invMass * row.impulse);
        A.w -= A.invI * (row.jA * row.impulse);
        B.v += row.n * (B.invMass * row.impulse);
        B.w += B.invI * (row.jB * row.impulse);
    }
}

void JointManager::solveJoint(JointCache& c, float invH, bool useBias) noexcept {
    SolverBody& A = *c.a;
    SolverBody& B = *c.b;
    const Softness& soft = c.soft;

    auto solveRow = [&](Row& row) noexcept {
        if (row.mass == 0.0f) return;
        const float cdot = cyskalyr::dot(row.n, B.v - A.v) + cyskalyr::dot(row.jB, B.w) - cyskalyr::dot(row.jA, A.w);
        float lambda = 0.0f;
        if (row.kind == RowKind::Motor) {
            lambda = -row.mass * (cdot - row.target);
            const float newImpulse = cyskalyr::clamp(row.impulse + lambda, -row.maxImpulse, row.maxImpulse);
            lambda = newImpulse - row.impulse;
            row.impulse = newImpulse;
        } else {
            float bias = 0.0f;
            float mScale = 1.0f;
            float iScale = 0.0f;
            if (row.kind == RowKind::Lower && row.C > 0.0f) {
                bias = row.C * invH; // speculative limit
            } else if (useBias) {
                bias = soft.biasRate * row.C;
                mScale = soft.massScale;
                iScale = soft.impulseScale;
            }
            lambda = -row.mass * mScale * (cdot + bias) - iScale * row.impulse;
            float newImpulse = row.impulse + lambda;
            if (row.kind == RowKind::Lower) {
                newImpulse = (cyskalyr::max)(newImpulse, 0.0f);
            }
            lambda = newImpulse - row.impulse;
            row.impulse = newImpulse;
        }
        if (lambda != 0.0f) {
            A.v -= row.n * (A.invMass * lambda);
            A.w -= A.invI * (row.jA * lambda);
            B.v += row.n * (B.invMass * lambda);
            B.w += B.invI * (row.jB * lambda);
        }
    };

    // 1. Angular drive (spring-damper toward the animation pose), clamped to maxDriveTorque * h per axis.
    if (c.useDrive && useBias) {
        for (int ax = 0; ax < 3; ++ax) {
            const cyskalyr::Vec3 axis = c.driveFrame[ax];
            const float cdot = cyskalyr::dot(B.w - A.w, axis);
            const float lambda = -c.driveMass[ax] * (cdot + c.driveBias[ax] + c.driveGamma * c.driveImpulse[ax]);
            const float newImpulse = cyskalyr::clamp(c.driveImpulse[ax] + lambda, -c.driveMaxImpulse, c.driveMaxImpulse);
            const float applied = newImpulse - c.driveImpulse[ax];
            c.driveImpulse[ax] = newImpulse;
            if (applied != 0.0f) {
                applyAngularImpulse(A, B, axis * applied);
            }
        }
    }

    // 2. Motors, then limits / locked rows.
    uint32_t motors = c.rowMask & kMotorRowMask;
    while (motors != 0) {
        const uint32_t r = static_cast<uint32_t>(std::countr_zero(motors));
        motors &= motors - 1;
        solveRow(c.rows[r]);
    }
    uint32_t others = c.rowMask & ~kMotorRowMask;
    while (others != 0) {
        const uint32_t r = static_cast<uint32_t>(std::countr_zero(others));
        others &= others - 1;
        solveRow(c.rows[r]);
    }

    float mScale = 1.0f;
    float iScale = 0.0f;
    float biasRate = 0.0f;
    if (useBias) {
        mScale = soft.massScale;
        iScale = soft.impulseScale;
        biasRate = soft.biasRate;
    }

    // 3. Angular lock block.
    if (c.angBlock == 3) {
        const cyskalyr::Vec3 cdot = B.w - A.w;
        const cyskalyr::Vec3 rhs = cdot + c.angC * biasRate;
        const cyskalyr::Vec3 L = (c.angKinv * rhs) * (-mScale) - c.angImpulse * iScale;
        c.angImpulse += L;
        applyAngularImpulse(A, B, L);
    } else if (c.angBlock == 2) {
        const cyskalyr::Vec3 b1 = c.frameA.c1;
        const cyskalyr::Vec3 b2 = c.frameA.c2;
        const cyskalyr::Vec3 dw = B.w - A.w;
        const float r1 = cyskalyr::dot(dw, b1) + biasRate * c.angC.x;
        const float r2 = cyskalyr::dot(dw, b2) + biasRate * c.angC.y;
        const float l1 = -mScale * (c.hingeK[0] * r1 + c.hingeK[1] * r2) - iScale * cyskalyr::dot(c.angImpulse, b1);
        const float l2 = -mScale * (c.hingeK[1] * r1 + c.hingeK[2] * r2) - iScale * cyskalyr::dot(c.angImpulse, b2);
        const cyskalyr::Vec3 L = b1 * l1 + b2 * l2;
        c.angImpulse += L;
        applyAngularImpulse(A, B, L);
    }

    // 4. Point block last (most important constraint).
    if (c.usePoint) {
        const cyskalyr::Vec3 cdot = (B.v + cyskalyr::cross(B.w, c.rB)) - (A.v + cyskalyr::cross(A.w, c.rA));
        const cyskalyr::Vec3 rhs = cdot + c.d * biasRate;
        const cyskalyr::Vec3 P = (c.pointKinv * rhs) * (-mScale) - c.pointImpulse * iScale;
        c.pointImpulse += P;
        applyLinearImpulse(A, B, c.rA, c.rB, P);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Saved states.

namespace {

constexpr uint32_t kJointsState = 0x544E494Au; // "JINT"

/// The fields of a joint, in the order of a saved state: written by a StateWriter, read by a StateReader.
template <typename Archive, typename Desc>
void visitDesc(Archive& ar, Desc& d) {
    ar(d.type);
    ar(d.bodyA);
    ar(d.bodyB);
    ar(d.localFrameA);
    ar(d.localFrameB);
    ar(d.breakForce);
    ar(d.breakTorque);
    ar(d.collideConnected);
    ar(d.stiffnessHertz);
    ar(d.dampingRatio);
    ar(d.minDistance);
    ar(d.maxDistance);
    ar(d.enableLimits);
    ar(d.lowerLimit);
    ar(d.upperLimit);
    ar(d.enableMotor);
    ar(d.motorTargetVelocity);
    ar(d.maxMotorForceOrTorque);
    ar(d.swingLimitY);
    ar(d.swingLimitZ);
    ar(d.twistLowerLimit);
    ar(d.twistUpperLimit);
    ar(d.enableAngularDrive);
    ar(d.targetRelativeRotation);
    ar(d.driveStiffness);
    ar(d.driveDamping);
    ar(d.maxDriveTorque);
    ar(d.frictionTorque);
    for (auto* axes : {&d.linearAxes, &d.angularAxes}) {
        for (auto& axis : *axes) {
            ar(axis.motion);
            ar(axis.lowerLimit);
            ar(axis.upperLimit);
            ar(axis.enableMotor);
            ar(axis.motorTargetVelocity);
            ar(axis.maxMotorForceOrTorque);
        }
    }
}

[[nodiscard]] bool acceptable(const JointDesc& d) noexcept {
    bool good = static_cast<uint32_t>(d.type) <= static_cast<uint32_t>(JointType::SixDof);
    for (uint32_t axis = 0; axis < 3; ++axis) {
        good &= static_cast<uint32_t>(d.linearAxes[axis].motion) <= static_cast<uint32_t>(AxisMotion::Free);
        good &= static_cast<uint32_t>(d.angularAxes[axis].motion) <= static_cast<uint32_t>(AxisMotion::Free);
    }
    return good;
}

} // namespace

void JointManager::saveState(StateWriter& out) const {
    out.begin(kJointsState);
    out(static_cast<uint32_t>(slots_.size()));
    out.list(freeSlots_);
    for (size_t i = 0; i < slots_.size(); ++i) {
        const JointSlot& s = slots_[i];
        out(s.generation);
        out(s.alive);
        if (!s.alive) continue;
        visitDesc(out, s.desc);
        out(s.broken);
        out(s.exclusionAdded);
        out(s.orphaned);
        out(s.anchorPose);
        out(s.lastForce);
        out(s.lastTorque);
        // Of the cache, what the next preparation starts from. The rest is computed again at every step.
        const JointCache& c = caches_[i];
        out(c.prevH);
        out(c.pointImpulse);
        out(c.angImpulse);
        out(c.driveImpulse);
        uint32_t rows = 0;
        for (uint32_t r = 0; r < kRowCount; ++r) {
            rows |= std::bit_cast<uint32_t>(c.rows[r].impulse) != 0u ? 1u << r : 0u;
        }
        out(rows);
        for (uint32_t r = 0; r < kRowCount; ++r) {
            if ((rows & (1u << r)) != 0) out(c.rows[r].impulse);
        }
    }
}

Status JointManager::restoreState(StateReader& in) {
    if (in.begin(kJointsState)) {
        const size_t start = in.position();
        if (readState(in, false)) {
            in.rewind(start);
            (void)readState(in, true);
        }
    }
    return in.status();
}

bool JointManager::readState(StateReader& in, bool apply) {
    uint32_t count = 0;
    in(count);
    const auto free = in.list<uint32_t>();
    if (!in.ok() || count > in.remaining()) { // a joint takes more than a byte
        in.fail();
        return false;
    }
    if (apply) {
        slots_.resize(count);
        caches_.resize(count);
        freeSlots_.resize(free.count);
        free.copyTo(freeSlots_.data());
        activeCount_ = count - free.count;
    }
    std::vector<uint8_t> isFree(apply ? 0u : count, uint8_t{0});
    for (size_t k = 0; !apply && k < free.count; ++k) {
        const uint32_t slot = free[k];
        if (slot >= count || isFree[slot] != 0) {
            in.fail();
            return false;
        }
        isFree[slot] = 1;
    }
    static const JointCache kFreshCache{}; // see createJoint
    for (uint32_t i = 0; i < count; ++i) {
        JointSlot s{};
        in(s.generation);
        in(s.alive);
        if (!apply && (s.generation == 0 || s.alive != (isFree[i] == 0))) in.fail();
        if (!in.ok()) return false;
        if (apply) caches_[i] = kFreshCache;
        if (s.alive) {
            visitDesc(in, s.desc);
            in(s.broken);
            in(s.exclusionAdded);
            in(s.orphaned);
            in(s.anchorPose);
            in(s.lastForce);
            in(s.lastTorque);
            float prevH = 0.0f;
            cyskalyr::Vec3 impulses[3];
            uint32_t rows = 0;
            in(prevH);
            for (cyskalyr::Vec3& impulse : impulses) in(impulse);
            in(rows);
            const auto rowImpulses = in.array<float>(static_cast<size_t>(std::popcount(rows)));
            if (!acceptable(s.desc) || rows >> kRowCount != 0) in.fail();
            if (!in.ok()) return false;
            if (apply) {
                JointCache& c = caches_[i];
                c.prevH = prevH;
                c.pointImpulse = impulses[0];
                c.angImpulse = impulses[1];
                c.driveImpulse = impulses[2];
                size_t next = 0;
                for (uint32_t r = 0; r < kRowCount; ++r) {
                    if ((rows & (1u << r)) != 0) c.rows[r].impulse = rowImpulses[next++];
                }
            }
        }
        if (apply) slots_[i] = s;
    }
    return in.ok();
}

} // namespace cyphys
