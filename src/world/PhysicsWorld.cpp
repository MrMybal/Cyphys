#include <CyInsightLib/Macros.hpp>
#include "cyphys/world/PhysicsWorld.h"
#include "cyphys/core/Hash.h"

#include <algorithm>
#include <cmath>

namespace cyphys {

namespace {

CYI_VALUE_DEFINE(TraceBodies, "Cyphys bodies", "bodies", UInt64);
CYI_VALUE_DEFINE(TracePairs, "Cyphys broad-phase pairs", "pairs", UInt64);
CYI_VALUE_DEFINE(TraceContacts, "Cyphys contact manifolds", "manifolds", UInt64);
CYI_VALUE_DEFINE(TraceIslands, "Cyphys active islands", "islands", UInt64);

inline void orderedPair(BodyId a, BodyId b, uint64_t& lo, uint64_t& hi) noexcept {
    lo = (a.packed() < b.packed()) ? a.packed() : b.packed();
    hi = (a.packed() < b.packed()) ? b.packed() : a.packed();
}

template <typename T>
inline bool lessLoHi(const T& x, const T& y) noexcept {
    return x.lo != y.lo ? x.lo < y.lo : x.hi < y.hi;
}

inline BroadPhaseLayer motionToLayer(MotionType mt) noexcept {
    return (mt == MotionType::Static) ? BroadPhaseLayer::Static : BroadPhaseLayer::Dynamic;
}

} // namespace

PhysicsWorld::PhysicsWorld(const PhysicsWorldConfig& config)
    : gravity_(config.gravity),
      solverSettings_(config.solver),
      simdBackend_(config.simdBackend),
      frameAllocator_(config.frameAllocatorBytes),
      bodies_(config.initialBodyCapacity) {
    if (config.jobSystem) {
        jobSystem_ = config.jobSystem;
    } else {
        ownedJobSystem_ = std::make_unique<WorkStealingJobSystem>(config.workerThreads);
        jobSystem_ = ownedJobSystem_.get();
    }

    chunkManifolds_.resize(64);
    for (auto& cm : chunkManifolds_) {
        cm.reserve(2 * kNarrowPhaseGrain);
    }
    broadPhasePairs_.reserve(1024);
    manifolds_.reserve(1024);
    islands_.reserve(256);
    constraintPairs_.reserve(256);
    prevContactPairKeys_.reserve(1024);
    curContactPairKeys_.reserve(1024);

    ccdSettings_.pairExclusionUser = this;
    ccdSettings_.isPairExcluded = [](const void* user, BodyId a, BodyId b) {
        return static_cast<const PhysicsWorld*>(user)->isCollisionExcluded(a, b);
    };
}

PhysicsWorld::~PhysicsWorld() = default;

BodyId PhysicsWorld::createBody(const BodyDesc& desc) {
    const BodyId id = bodies_.allocate(desc);
    if (broadPhaseActive_.size() < bodies_.slotCount()) {
        broadPhaseActive_.resize(bodies_.slotCount(), 1);
    }
    broadPhaseActive_[id.index] = 1;
    {
        const auto lock = queries_.lockForWrite();
        syncBodyToBroadPhase(id.index);
    }
    // The read snapshot is published once per step() (publishing per creation made bulk loading O(N^2)).
    return id;
}

bool PhysicsWorld::destroyBody(BodyId id) {
    if (!bodies_.isValid(id)) {
        return false;
    }
    const BroadPhaseLayer layer = motionToLayer(bodies_.motionType[id.index]);
    broadPhase_.remove(layer, id);
    {
        const auto lock = queries_.lockForWrite();
        queries_.removeBody(id);
    }
    bodies_.destroy(id);
    return true;
}

void PhysicsWorld::addCollisionExclusion(BodyId a, BodyId b) {
    if (!a.valid() || !b.valid() || a == b) return;
    CollisionExclusion key{};
    orderedPair(a, b, key.lo, key.hi);
    auto it = std::lower_bound(collisionExclusions_.begin(), collisionExclusions_.end(), key, lessLoHi<CollisionExclusion>);
    if (it != collisionExclusions_.end() && it->lo == key.lo && it->hi == key.hi) {
        ++it->refCount;
        return;
    }
    key.refCount = 1;
    collisionExclusions_.insert(it, key);
}

void PhysicsWorld::removeCollisionExclusion(BodyId a, BodyId b) {
    if (!a.valid() || !b.valid()) return;
    CollisionExclusion key{};
    orderedPair(a, b, key.lo, key.hi);
    auto it = std::lower_bound(collisionExclusions_.begin(), collisionExclusions_.end(), key, lessLoHi<CollisionExclusion>);
    if (it == collisionExclusions_.end() || it->lo != key.lo || it->hi != key.hi) return;
    if (--it->refCount == 0) {
        collisionExclusions_.erase(it);
    }
}

bool PhysicsWorld::isCollisionExcluded(BodyId a, BodyId b) const noexcept {
    if (collisionExclusions_.empty()) return false;
    CollisionExclusion key{};
    orderedPair(a, b, key.lo, key.hi);
    auto it = std::lower_bound(collisionExclusions_.begin(), collisionExclusions_.end(), key, lessLoHi<CollisionExclusion>);
    return it != collisionExclusions_.end() && it->lo == key.lo && it->hi == key.hi;
}

bool PhysicsWorld::isPairExcluded(uint32_t idxA, uint32_t idxB) const noexcept {
    return isCollisionExcluded(bodies_.idAt(idxA), bodies_.idAt(idxB));
}

bool PhysicsWorld::isBodyValid(BodyId id) const noexcept {
    return bodies_.isValid(id);
}

cyskalyr::WorldRigidTransform PhysicsWorld::getBodyTransform(BodyId id) const noexcept {
    if (!bodies_.isValid(id)) return cyskalyr::WorldRigidTransform::identity();
    return cyskalyr::WorldRigidTransform{bodies_.positionAt(id.index), bodies_.rotationAt(id.index)};
}

void PhysicsWorld::setBodyTransform(BodyId id, const cyskalyr::WorldRigidTransform& tf) {
    if (!bodies_.isValid(id)) return;
    bodies_.setPositionAt(id.index, tf.translation);
    bodies_.setRotationAt(id.index, tf.rotation);
    bodies_.updateWorldInertia(id.index);
    if (bodies_.motionType[id.index] != MotionType::Static) {
        bodies_.sleeping[id.index] = 0;
        bodies_.sleepTimer[id.index] = 0.0f;
    }
    const auto lock = queries_.lockForWrite();
    syncBodyToBroadPhase(id.index);
}

cyskalyr::Vec3 PhysicsWorld::getBodyLinearVelocity(BodyId id) const noexcept {
    if (!bodies_.isValid(id)) return cyskalyr::Vec3::zero();
    return bodies_.linearVelocityAt(id.index);
}

cyskalyr::Vec3 PhysicsWorld::getBodyAngularVelocity(BodyId id) const noexcept {
    if (!bodies_.isValid(id)) return cyskalyr::Vec3::zero();
    return bodies_.angularVelocityAt(id.index);
}

void PhysicsWorld::setBodyLinearVelocity(BodyId id, const cyskalyr::Vec3& v) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] == MotionType::Static) return;
    bodies_.setLinearVelocityAt(id.index, v);
    if (cyskalyr::lengthSquared(v) > 0.0f) {
        bodies_.sleeping[id.index] = 0;
        bodies_.sleepTimer[id.index] = 0.0f;
    }
}

void PhysicsWorld::setBodyAngularVelocity(BodyId id, const cyskalyr::Vec3& w) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] == MotionType::Static) return;
    bodies_.setAngularVelocityAt(id.index, w);
    if (cyskalyr::lengthSquared(w) > 0.0f) {
        bodies_.sleeping[id.index] = 0;
        bodies_.sleepTimer[id.index] = 0.0f;
    }
}

void PhysicsWorld::applyForce(BodyId id, const cyskalyr::Vec3& force) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] != MotionType::Dynamic) return;
    bodies_.forceX[id.index] += force.x;
    bodies_.forceY[id.index] += force.y;
    bodies_.forceZ[id.index] += force.z;
    if (cyskalyr::lengthSquared(force) > 0.0f) wakeBody(id);
}

void PhysicsWorld::applyTorque(BodyId id, const cyskalyr::Vec3& torque) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] != MotionType::Dynamic) return;
    bodies_.torqueX[id.index] += torque.x;
    bodies_.torqueY[id.index] += torque.y;
    bodies_.torqueZ[id.index] += torque.z;
    if (cyskalyr::lengthSquared(torque) > 0.0f) wakeBody(id);
}

void PhysicsWorld::applyImpulse(BodyId id, const cyskalyr::Vec3& impulse) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] != MotionType::Dynamic) return;
    const float im = bodies_.invMass[id.index];
    bodies_.velX[id.index] += impulse.x * im;
    bodies_.velY[id.index] += impulse.y * im;
    bodies_.velZ[id.index] += impulse.z * im;
    if (cyskalyr::lengthSquared(impulse) > 0.0f) wakeBody(id);
}

void PhysicsWorld::applyImpulseAtPoint(BodyId id, const cyskalyr::Vec3& impulse, const cyskalyr::DVec3& worldPoint) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] != MotionType::Dynamic) return;
    applyImpulse(id, impulse);
    const uint32_t idx = id.index;
    const cyskalyr::DVec3 com = bodies_.positionAt(idx) + cyskalyr::DVec3(cyskalyr::rotate(bodies_.rotationAt(idx), bodies_.localCom[idx]));
    const cyskalyr::Vec3 r = cyskalyr::Vec3(worldPoint - com);
    const cyskalyr::Vec3 dw = bodies_.worldInvInertia[id.index] * cyskalyr::cross(r, impulse);
    bodies_.angVelX[id.index] += dw.x;
    bodies_.angVelY[id.index] += dw.y;
    bodies_.angVelZ[id.index] += dw.z;
}

bool PhysicsWorld::isBodySleeping(BodyId id) const noexcept {
    if (!bodies_.isValid(id)) return true;
    return bodies_.sleeping[id.index] != 0;
}

void PhysicsWorld::wakeBody(BodyId id) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] == MotionType::Static) return;
    bodies_.sleeping[id.index] = 0;
    bodies_.sleepTimer[id.index] = 0.0f;
}

void PhysicsWorld::setBodyMotionType(BodyId id, MotionType newType, float massOverride) {
    if (!bodies_.isValid(id)) return;
    const uint32_t idx = id.index;
    const MotionType oldType = bodies_.motionType[idx];
    if (oldType == newType && massOverride <= 0.0f) return;

    const BroadPhaseLayer oldLayer = motionToLayer(oldType);
    const BroadPhaseLayer newLayer = motionToLayer(newType);
    if (oldLayer != newLayer) {
        broadPhase_.remove(oldLayer, id);
    }

    bodies_.motionType[idx] = newType;
    bodies_.computeMassProperties(idx, massOverride);
    if (newType == MotionType::Dynamic) {
        bodies_.sleeping[idx] = 0;
        bodies_.sleepTimer[idx] = 0.0f;
    } else {
        // Accumulated forces must not resurface if the body later becomes dynamic again.
        bodies_.forceX[idx] = bodies_.forceY[idx] = bodies_.forceZ[idx] = 0.0f;
        bodies_.torqueX[idx] = bodies_.torqueY[idx] = bodies_.torqueZ[idx] = 0.0f;
        if (newType == MotionType::Static) {
            bodies_.setLinearVelocityAt(idx, cyskalyr::Vec3::zero());
            bodies_.setAngularVelocityAt(idx, cyskalyr::Vec3::zero());
            bodies_.sleeping[idx] = 1;
        } else {
            bodies_.sleeping[idx] = 0;
        }
    }
    bodies_.updateWorldInertia(idx);
    const auto lock = queries_.lockForWrite();
    syncBodyToBroadPhase(idx);
}

void PhysicsWorld::notifyShapeBoundsChanged(BodyId id) {
    if (!bodies_.isValid(id)) return;
    const auto lock = queries_.lockForWrite();
    syncBodyToBroadPhase(id.index);
}

void PhysicsWorld::setConstraintHooks(
    std::function<void(std::vector<std::pair<uint32_t, uint32_t>>&)> collectPairs,
    SubstepConstraintHooks hooks) {
    collectConstraintPairs_ = std::move(collectPairs);
    constraintHooks_ = std::move(hooks);
    hasConstraintHooks_ = true;
}

cyskalyr::Aabb PhysicsWorld::bodyLocalBounds(uint32_t idx) const noexcept {
    if (bodies_.shapes[idx]) {
        return bodies_.shapes[idx]->localBounds();
    }
    if (bodies_.complexShapes[idx]) {
        return bodies_.complexShapes[idx]->localBounds();
    }
    return cyskalyr::Aabb::fromCenterExtents(cyskalyr::Vec3::zero(), {1.0f, 1.0f, 1.0f}); // cm
}

void PhysicsWorld::syncBodyToBroadPhase(uint32_t idx, const cyskalyr::DVec3& predictedDisplacement, bool shapesUnchanged) {
    syncBodyToPairTree(idx, predictedDisplacement);
    syncBodyToQueries(idx, shapesUnchanged);
}

void PhysicsWorld::syncBodyToPairTree(uint32_t idx, const cyskalyr::DVec3& predictedDisplacement, bool enlargeOnly) {
    if (!bodies_.alive[idx]) return;
    const BodyId id = bodies_.idAt(idx);
    const cyskalyr::WorldRigidTransform tf{bodies_.positionAt(idx), bodies_.rotationAt(idx)};
    const cyskalyr::DAabb worldBox = cyskalyr::inflated(cyskalyr::transformed(tf, bodyLocalBounds(idx)), static_cast<double>(solverSettings_.speculativeDistance));
    broadPhase_.update(motionToLayer(bodies_.motionType[idx]), id, worldBox, predictedDisplacement, enlargeOnly);
}

void PhysicsWorld::syncBodyToQueries(uint32_t idx, bool shapesUnchanged, bool enlargeOnly, const cyskalyr::DVec3& predictedDisplacement) {
    if (!bodies_.alive[idx]) return;
    const BodyId id = bodies_.idAt(idx);
    const cyskalyr::WorldRigidTransform tf{bodies_.positionAt(idx), bodies_.rotationAt(idx)};
    const BroadPhaseLayer layer = motionToLayer(bodies_.motionType[idx]);

    // Per-step moves: shapes / filter / layer are unchanged, so skip building a QueryBodyEntry
    // (three shared_ptr copies = six atomic operations per body per step).
    if (shapesUnchanged && queries_.updateBodyTransform(id, tf, enlargeOnly, predictedDisplacement)) {
        return;
    }

    QueryBodyEntry qEntry{};
    qEntry.bodyId = id;
    qEntry.transform = tf;
    qEntry.filter = bodies_.filters[idx];
    qEntry.layer = layer;
    qEntry.simpleShape = bodies_.shapes[idx];
    qEntry.complexShape = bodies_.complexShapes[idx];
    qEntry.visibilityShape = bodies_.visibilityShapes[idx];
    qEntry.isTrigger = bodies_.isTrigger[idx] != 0;
    queries_.upsertBody(qEntry);
}

void PhysicsWorld::optimizeBroadPhase() {
    const auto lock = queries_.lockForWrite();
    broadPhase_.optimize(true);
    queries_.optimizeBroadPhase(true);
}

void PhysicsWorld::step(float dt) {
    CYI_SCOPE("Cyphys/World/step");
    // Rejects zero, negative, NaN and infinite timesteps (NaN would poison the whole state).
    if (!(dt > 1e-12f) || !cyskalyr::isFinite(dt)) {
        CYI_LOG(Warning, "Cyphys/World", "Ignored invalid timestep");
        return;
    }

    frameAllocator_.reset();
    ++stepCount_;
    CYI_VALUE_SET(TraceBodies, bodies_.activeCount());

    if (preStepHook_) {
        preStepHook_(dt);
    }

    // 0. Continuous Collision Detection (TOI cast for fast CCD-enabled bodies)
    ccd_.resolveFastBodies(bodies_, queries_, dt, ccdSettings_);

    // 1. Advance kinematic bodies. Dynamic proxies were refreshed (with predicted displacement) at the end
    //    of the previous step; only CCD bodies, whose pose may just have moved to their TOI, need a resync.
    const uint32_t n = bodies_.slotCount();
    {
    CYI_SCOPE("Cyphys/World/kinematics");
    const auto queryLock = queries_.lockForWrite();
    // Static trees changed by many insertions or removals are rebuilt top-down (same results, faster).
    broadPhase_.optimize(false);
    queries_.optimizeBroadPhase(false);
    for (uint32_t i = 0; i < n; ++i) {
        if (!bodies_.alive[i]) continue;
        if (bodies_.motionType[i] == MotionType::Kinematic) {
            const cyskalyr::Vec3 v = bodies_.linearVelocityAt(i);
            const cyskalyr::Vec3 w = bodies_.angularVelocityAt(i);
            bodies_.posX[i] += static_cast<double>(v.x * dt);
            bodies_.posY[i] += static_cast<double>(v.y * dt);
            bodies_.posZ[i] += static_cast<double>(v.z * dt);
            if (cyskalyr::lengthSquared(w) > 0.0f) {
                bodies_.setRotationAt(i, cyskalyr::integrateRotation(bodies_.rotationAt(i), w, dt));
            }
            syncBodyToBroadPhase(i, cyskalyr::DVec3::zero(), true);
        } else if (bodies_.motionType[i] == MotionType::Dynamic && !bodies_.sleeping[i] && bodies_.ccdEnabled[i]) {
            syncBodyToBroadPhase(i, cyskalyr::DVec3(bodies_.linearVelocityAt(i)) * static_cast<double>(dt), true);
        }
    }
    }

    // Sleeping dynamic proxies are flagged inactive so sleeping-vs-sleeping / sleeping-vs-static pairs are
    // skipped by the pair search. Synced here, right before the search, so wakes from any source
    // (wakeBody, setters, islands of the previous step) are honoured.
    if (broadPhaseActive_.size() < n) {
        broadPhaseActive_.resize(n, 1);
    }
    for (uint32_t i = 0; i < n; ++i) {
        if (!bodies_.alive[i] || bodies_.motionType[i] != MotionType::Dynamic) continue;
        const uint8_t active = bodies_.sleeping[i] ? 0 : 1;
        if (broadPhaseActive_[i] != active) {
            broadPhaseActive_[i] = active;
            broadPhase_.setActive(bodies_.idAt(i), active != 0);
        }
    }

    // 2. Broad-phase overlapping pairs (deterministically sorted)
    broadPhase_.rebuildDynamicTree();
    broadPhase_.computeOverlappingPairs(broadPhasePairs_, jobSystem_);

    // 3. Parallel narrow-phase into per-chunk buffers. Chunks are fixed-size slices of the sorted pair list,
    //    so concatenating them in chunk order yields the same manifold order for any worker count: no sort,
    //    no shared per-worker buffers and no reliance on IJobSystem worker indices.
    const size_t pairCount = broadPhasePairs_.size();
    CYI_VALUE_SET(TracePairs, pairCount);
    const size_t chunkCount = (pairCount + kNarrowPhaseGrain - 1) / kNarrowPhaseGrain;
    if (chunkManifolds_.size() < chunkCount) {
        chunkManifolds_.resize(chunkCount);
    }
    for (size_t c = 0; c < chunkCount; ++c) {
        chunkManifolds_[c].clear();
    }

    // Parallelised over CHUNK indices: whatever ranges an IJobSystem hands out, each chunk (and its output
    // buffer) is owned by exactly one invocation.
    // One separating-axis cache byte per pair, kept by the broad phase with the pair (each pair is owned by the
    // single invocation that handles its chunk).
    // The captures sit in one struct taken by reference: std::function then keeps the lambda in place on every
    // standard library (libstdc++ allocates beyond 16 bytes), and a step allocates nothing.
    const struct { size_t pairCount; uint8_t* pairCache; } narrow{pairCount, broadPhase_.pairCacheData()};
    jobSystem_->parallelFor(chunkCount, 1, [this, &narrow](size_t chunkFirst, size_t chunkLast, size_t /*workerIdx*/) {
        CYI_SCOPE("Cyphys/World/narrowPhase");
        for (size_t chunk = chunkFirst; chunk < chunkLast; ++chunk) {
            const size_t chunkBegin = chunk * kNarrowPhaseGrain;
            const size_t chunkEnd = (std::min)(narrow.pairCount, chunkBegin + kNarrowPhaseGrain);
            auto& out = chunkManifolds_[chunk];
            for (size_t p = chunkBegin; p < chunkEnd; ++p) {
                const BodyId idA = broadPhasePairs_[p].a;
                const BodyId idB = broadPhasePairs_[p].b;
                if (!bodies_.isValid(idA) || !bodies_.isValid(idB)) continue;
                const uint32_t iA = idA.index;
                const uint32_t iB = idB.index;

                if (bodies_.sleeping[iA] && bodies_.sleeping[iB]) continue;
                if (bodies_.motionType[iA] != MotionType::Dynamic && bodies_.motionType[iB] != MotionType::Dynamic) {
                    continue;
                }

                const auto response = CollisionFilter::evaluatePair(bodies_.filters[iA], bodies_.filters[iB]);
                if (response == CollisionResponse::Ignore) continue;
                if (isPairExcluded(iA, iB)) continue;

                const Shape* sA = bodies_.shapes[iA] ? bodies_.shapes[iA].get() : bodies_.complexShapes[iA].get();
                const Shape* sB = bodies_.shapes[iB] ? bodies_.shapes[iB].get() : bodies_.complexShapes[iB].get();
                if (!sA || !sB) continue;

                // Compute collision in pair-local LWC frame centered at body A's cyskalyr::DVec3!
                const cyskalyr::DVec3 pairOrigin = bodies_.positionAt(iA);
                const cyskalyr::RigidTransform tfA{cyskalyr::Vec3::zero(), bodies_.rotationAt(iA)};
                const cyskalyr::RigidTransform tfB{cyskalyr::toCameraRelative(bodies_.positionAt(iB), pairOrigin), bodies_.rotationAt(iB)};

                const size_t startIdx = out.size();
                collideShapes(*sA, tfA, *sB, tfB, solverSettings_.speculativeDistance, out, narrow.pairCache[p]);

                const auto& matA = bodies_.materials[iA];
                const auto& matB = bodies_.materials[iB];
                const float frictionProduct = matA.friction * matB.friction;
                const float combinedFriction = (frictionProduct > 0.0f) ? cyskalyr::sqrt(frictionProduct) : 0.0f;
                const float combinedRestitution = (cyskalyr::max)(matA.restitution, matB.restitution);
                const float combinedThresh = (cyskalyr::min)(matA.restitutionThreshold, matB.restitutionThreshold);
                const bool trigger = (response == CollisionResponse::Overlap)
                    || (bodies_.isTrigger[iA] != 0) || (bodies_.isTrigger[iB] != 0);

                for (size_t mi = startIdx; mi < out.size(); ++mi) {
                    auto& m = out[mi];
                    m.bodyA = idA;
                    m.bodyB = idB;
                    m.indexA = iA;
                    m.indexB = iB;
                    m.friction = combinedFriction;
                    m.restitution = combinedRestitution;
                    m.restitutionThreshold = combinedThresh;
                    m.isTrigger = trigger;
                }
            }
        }
    });

    {
        CYI_SCOPE("Cyphys/World/mergeContacts");
        // Merge chunks in order (deterministic for 1..N threads).
        manifolds_.clear();
        for (size_t c = 0; c < chunkCount; ++c) {
            const auto& cm = chunkManifolds_[c];
            manifolds_.insert(manifolds_.end(), cm.begin(), cm.end());
        }
    }
    CYI_VALUE_SET(TraceContacts, manifolds_.size());

    // 4. Collect constraint pairs & build deterministic islands
    {
        CYI_SCOPE("Cyphys/World/constraintPairs");
        constraintPairs_.clear();
        if (hasConstraintHooks_ && collectConstraintPairs_) {
            collectConstraintPairs_(constraintPairs_);
        }
    }
    const size_t activeIslandCount = islandBuilder_.build(bodies_, manifolds_, constraintPairs_, islands_);
    CYI_VALUE_SET(TraceIslands, activeIslandCount);

    // 5. Solve all islands with TGS Soft (parallel across independent islands)
    solver_.solveIslands(
        bodies_,
        manifolds_,
        islands_,
        activeIslandCount,
        gravity_,
        dt,
        stepCount_,
        solverSettings_,
        *jobSystem_,
        hasConstraintHooks_ ? &constraintHooks_ : nullptr,
        &constraintPairs_);

    if (postStepHook_) {
        postStepHook_(dt);
    }

    // 6. Sync moved dynamic bodies back to BroadPhase + SceneQueries, with the displacement predicted for the
    //    next step so the fat AABB already covers it (this replaces a second per-step proxy update).
    //    Two passes: in parallel, every awake body computes its bounds, stores its query transform and checks
    //    whether it left its fat bounds (reads only, or writes to its own entry); then, on this thread and in
    //    body order, only those that left are reinserted. The trees see the same updates in the same order as
    //    a serial sync.
    {
        CYI_SCOPE("Cyphys/World/sync");
        const auto queryLock = queries_.lockForWrite();
        if (syncFlags_.size() < n) {
            syncFlags_.resize(n);
        }
        jobSystem_->parallelFor(n, 256, [this, dt](size_t first, size_t last, size_t) {
            for (size_t k = first; k < last; ++k) {
                const uint32_t i = static_cast<uint32_t>(k);
                uint8_t flags = 0;
                if (bodies_.alive[i] && bodies_.motionType[i] == MotionType::Dynamic && !bodies_.sleeping[i]) {
                    const BodyId id = bodies_.idAt(i);
                    const cyskalyr::WorldRigidTransform tf{bodies_.positionAt(i), bodies_.rotationAt(i)};
                    const cyskalyr::DAabb worldBox = cyskalyr::inflated(
                        cyskalyr::transformed(tf, bodyLocalBounds(i)), static_cast<double>(solverSettings_.speculativeDistance));
                    flags = kSyncAwake;
                    if (broadPhase_.needsUpdate(BroadPhaseLayer::Dynamic, id, worldBox)) {
                        flags |= kSyncBroadPhase;
                    }
                    switch (queries_.stageBodyTransform(id, tf)) {
                    case SceneQueries::StagedTransform::Done: break;
                    case SceneQueries::StagedTransform::NeedsTreeUpdate: flags |= kSyncQueryTree; break;
                    case SceneQueries::StagedTransform::UnknownBody: flags |= kSyncQueryEntry; break;
                    }
                }
                syncFlags_[i] = flags;
            }
        });
        {
        CYI_SCOPE("Cyphys/World/syncTrees");
        // When at least one dynamic leaf in eight left its fat bounds, the tree is rebuilt top-down anyway (the
        // rebuild depends on the leaves only): those leaves are then only enlarged in place, with the same fat
        // bounds as a reinsertion, and the tree is rebuilt right away. Same leaves, same pairs and same query
        // hits, without the reinsertions. Queries made between two steps see the rebuilt tree.
        size_t leavingPairs = 0;
        size_t leavingQueries = 0;
        for (uint32_t i = 0; i < n; ++i) {
            leavingPairs += (syncFlags_[i] & kSyncBroadPhase) != 0 ? 1u : 0u;
            leavingQueries += (syncFlags_[i] & kSyncQueryTree) != 0 ? 1u : 0u;
        }
        const bool rebuildPairs = leavingPairs != 0 && broadPhase_.dynamicRebuildDue(leavingPairs);
        const bool rebuildQueries = leavingQueries != 0 && queries_.dynamicRebuildDue(leavingQueries);
        // The pair tree and the query trees share nothing: each is updated in body order by its own task, so
        // both see the same sequence of updates as a single loop would give them.
        const struct { uint32_t n; float dt; bool rebuildPairs; bool rebuildQueries; } trees{n, dt, rebuildPairs, rebuildQueries};
        jobSystem_->parallelFor(2, 1, [this, &trees](size_t first, size_t last, size_t) {
            for (size_t task = first; task < last; ++task) {
                const bool pairTree = task == 0;
                const uint8_t mask = pairTree ? (kSyncBroadPhase | kSyncQueryEntry) : (kSyncQueryTree | kSyncQueryEntry);
                for (uint32_t i = 0; i < trees.n; ++i) {
                    const uint8_t flags = syncFlags_[i];
                    if ((flags & mask) == 0) continue;
                    if (pairTree) {
                        // A body unknown to the queries gets a plain update here (no enlargement), as before.
                        const bool enlarge = trees.rebuildPairs && (flags & kSyncQueryEntry) == 0;
                        syncBodyToPairTree(i, cyskalyr::DVec3(bodies_.linearVelocityAt(i)) * static_cast<double>(trees.dt), enlarge);
                    } else {
                        // Fat bounds stretched along the predicted motion, as in the pair tree.
                        syncBodyToQueries(i, (flags & kSyncQueryEntry) == 0, trees.rebuildQueries,
                                          cyskalyr::DVec3(bodies_.linearVelocityAt(i)) * static_cast<double>(trees.dt));
                    }
                }
                if (pairTree && trees.rebuildPairs) {
                    broadPhase_.rebuildDynamicTree();
                } else if (!pairTree && trees.rebuildQueries) {
                    queries_.rebuildDynamicTree();
                }
            }
        });
        }
    }

    // 7. Dispatch contact events (if listener registered)
    if (contactListener_) {
        dispatchContactEvents();
    }

    // 8. Publish lock-free read snapshot for Cyveyl
    {
        CYI_SCOPE("Cyphys/World/publishSnapshot");
        bodies_.publishSnapshot(stepCount_);
    }
}

void PhysicsWorld::dispatchContactEvents() {
    CYI_SCOPE("Cyphys/World/contactEvents");
    // One event per body pair per step. Manifolds of the same pair are contiguous (chunk order follows the
    // sorted broad-phase pair list), so compound / mesh sub-manifolds are aggregated here.
    curContactPairKeys_.clear();
    const size_t mCount = manifolds_.size();
    for (size_t first = 0; first < mCount;) {
        size_t last = first + 1;
        while (last < mCount && manifolds_[last].bodyA == manifolds_[first].bodyA
               && manifolds_[last].bodyB == manifolds_[first].bodyB) {
            ++last;
        }

        const ContactManifold& m0 = manifolds_[first];
        bool touching = false;
        float totalImp = 0.0f;
        float minRelVel = 0.0f;
        float deepest = 1e30f;
        const ContactManifold* deepestManifold = nullptr;
        uint8_t deepestPoint = 0;
        for (size_t mi = first; mi < last; ++mi) {
            const ContactManifold& m = manifolds_[mi];
            for (uint8_t p = 0; p < m.pointCount; ++p) {
                const ContactPoint& cp = m.points[p];
                // Speculative points (positive gap) that received no impulse are not real contacts yet.
                if (cp.separation <= 0.0f || cp.totalNormalImpulse > 0.0f) touching = true;
                totalImp += cp.totalNormalImpulse;
                minRelVel = (cyskalyr::min)(minRelVel, cp.relativeVelocity);
                if (cp.separation < deepest) {
                    deepest = cp.separation;
                    deepestManifold = &m;
                    deepestPoint = p;
                }
            }
        }

        if (touching && deepestManifold) {
            ContactPairKey key{};
            orderedPair(m0.bodyA, m0.bodyB, key.lo, key.hi);
            key.a = m0.bodyA;
            key.b = m0.bodyB;
            curContactPairKeys_.push_back(key);

            ContactEvent ev{};
            ev.bodyA = m0.bodyA;
            ev.bodyB = m0.bodyB;
            ev.normal = deepestManifold->normal;
            ev.isTrigger = m0.isTrigger;
            const ContactPoint& dp = deepestManifold->points[deepestPoint];
            ev.worldPoint = bodies_.positionAt(m0.indexA) + cyskalyr::DVec3(cyskalyr::rotate(bodies_.rotationAt(m0.indexA), dp.localPointA));
            ev.normalImpulse = totalImp;
            ev.approachSpeed = -minRelVel; // pre-solve normal approach speed (>= 0)

            const bool existed = std::binary_search(prevContactPairKeys_.begin(), prevContactPairKeys_.end(), key);
            if (existed) {
                contactListener_->onContactPersisted(ev);
            } else {
                contactListener_->onContactAdded(ev);
            }
        }
        first = last;
    }

    std::sort(curContactPairKeys_.begin(), curContactPairKeys_.end());
    curContactPairKeys_.erase(std::unique(curContactPairKeys_.begin(), curContactPairKeys_.end()), curContactPairKeys_.end());

    // Detect removed pairs. Pairs whose bodies are both asleep produce no manifolds but are still in contact:
    // carry them over silently instead of emitting Removed now and Added again on wake-up.
    const auto curEnd = static_cast<std::ptrdiff_t>(curContactPairKeys_.size());
    for (const ContactPairKey& prevKey : prevContactPairKeys_) {
        if (std::binary_search(curContactPairKeys_.begin(), curContactPairKeys_.begin() + curEnd, prevKey)) {
            continue;
        }
        if (bodies_.isValid(prevKey.a) && bodies_.isValid(prevKey.b)
            && bodies_.sleeping[prevKey.a.index] != 0 && bodies_.sleeping[prevKey.b.index] != 0) {
            curContactPairKeys_.push_back(prevKey);
            continue;
        }
        contactListener_->onContactRemoved(prevKey.a, prevKey.b);
    }
    if (static_cast<std::ptrdiff_t>(curContactPairKeys_.size()) != curEnd) {
        std::sort(curContactPairKeys_.begin(), curContactPairKeys_.end());
    }
    prevContactPairKeys_.swap(curContactPairKeys_);
}

uint64_t PhysicsWorld::stateHash64() const noexcept {
    Hasher64 h;
    const uint32_t n = bodies_.slotCount();
    h.writeU32(n);
    for (uint32_t i = 0; i < n; ++i) {
        if (!bodies_.alive[i]) continue;
        h.writeU64(bodies_.idAt(i).packed());
        h.writeDouble(bodies_.posX[i]);
        h.writeDouble(bodies_.posY[i]);
        h.writeDouble(bodies_.posZ[i]);
        h.writeFloat(bodies_.rotX[i]);
        h.writeFloat(bodies_.rotY[i]);
        h.writeFloat(bodies_.rotZ[i]);
        h.writeFloat(bodies_.rotW[i]);
        h.writeFloat(bodies_.velX[i]);
        h.writeFloat(bodies_.velY[i]);
        h.writeFloat(bodies_.velZ[i]);
        h.writeFloat(bodies_.angVelX[i]);
        h.writeFloat(bodies_.angVelY[i]);
        h.writeFloat(bodies_.angVelZ[i]);
        h.writeU8(bodies_.sleeping[i]);
    }
    return h.finish();
}

void PhysicsWorld::debugDraw(IDebugRenderer& renderer) const {
    const uint32_t n = bodies_.slotCount();
    for (uint32_t i = 0; i < n; ++i) {
        if (!bodies_.alive[i]) continue;
        const cyskalyr::WorldRigidTransform tf{bodies_.positionAt(i), bodies_.rotationAt(i)};
        const Shape* s = bodies_.shapes[i] ? bodies_.shapes[i].get() : bodies_.complexShapes[i].get();
        if (!s) continue;
        const uint32_t color = (bodies_.motionType[i] == MotionType::Static)
            ? 0xFF888888u
            : (bodies_.sleeping[i] ? 0xFF44AAFFu : 0xFF44FF44u);
        renderer.drawAabb(cyskalyr::transformed(tf, s->localBounds()), color);
    }
}

} // namespace cyphys
