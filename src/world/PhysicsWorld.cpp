#include "cyphys/world/PhysicsWorld.h"
#include "cyphys/core/Hash.h"

#include <algorithm>
#include <cmath>

namespace cyphys {

namespace {

inline uint64_t makePairKey(BodyId a, BodyId b) noexcept {
    const uint64_t lo = (a.packed() < b.packed()) ? a.packed() : b.packed();
    const uint64_t hi = (a.packed() < b.packed()) ? b.packed() : a.packed();
    return lo ^ (hi * 0x9E3779B97F4A7C15ull);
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

    const size_t workers = jobSystem_->workerCount();
    threadManifolds_.resize(workers);
    for (auto& tm : threadManifolds_) {
        tm.reserve(256);
    }
    broadPhasePairs_.reserve(1024);
    manifolds_.reserve(1024);
    islands_.reserve(256);
    constraintPairs_.reserve(256);
    prevContactPairKeys_.reserve(1024);
    curContactPairKeys_.reserve(1024);
}

PhysicsWorld::~PhysicsWorld() = default;

BodyId PhysicsWorld::createBody(const BodyDesc& desc) {
    const BodyId id = bodies_.allocate(desc);
    syncBodyToBroadPhase(id.index);
    bodies_.publishSnapshot(stepCount_);
    return id;
}

bool PhysicsWorld::destroyBody(BodyId id) {
    if (!bodies_.isValid(id)) {
        return false;
    }
    const BroadPhaseLayer layer = motionToLayer(bodies_.motionType[id.index]);
    broadPhase_.remove(layer, id);
    queries_.removeBody(id);
    bodies_.destroy(id);
    return true;
}

bool PhysicsWorld::isBodyValid(BodyId id) const noexcept {
    return bodies_.isValid(id);
}

WorldTransform PhysicsWorld::getBodyTransform(BodyId id) const noexcept {
    if (!bodies_.isValid(id)) return WorldTransform::identity();
    return WorldTransform{bodies_.positionAt(id.index), bodies_.rotationAt(id.index)};
}

void PhysicsWorld::setBodyTransform(BodyId id, const WorldTransform& tf) {
    if (!bodies_.isValid(id)) return;
    bodies_.setPositionAt(id.index, tf.position);
    bodies_.setRotationAt(id.index, tf.rotation);
    bodies_.updateWorldInertia(id.index);
    if (bodies_.motionType[id.index] != MotionType::Static) {
        bodies_.sleeping[id.index] = 0;
        bodies_.sleepTimer[id.index] = 0.0f;
    }
    syncBodyToBroadPhase(id.index);
}

Vec3 PhysicsWorld::getBodyLinearVelocity(BodyId id) const noexcept {
    if (!bodies_.isValid(id)) return Vec3::zero();
    return bodies_.linearVelocityAt(id.index);
}

Vec3 PhysicsWorld::getBodyAngularVelocity(BodyId id) const noexcept {
    if (!bodies_.isValid(id)) return Vec3::zero();
    return bodies_.angularVelocityAt(id.index);
}

void PhysicsWorld::setBodyLinearVelocity(BodyId id, const Vec3& v) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] == MotionType::Static) return;
    bodies_.setLinearVelocityAt(id.index, v);
    if (v.lengthSq() > 0.0f) {
        bodies_.sleeping[id.index] = 0;
        bodies_.sleepTimer[id.index] = 0.0f;
    }
}

void PhysicsWorld::setBodyAngularVelocity(BodyId id, const Vec3& w) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] == MotionType::Static) return;
    bodies_.setAngularVelocityAt(id.index, w);
    if (w.lengthSq() > 0.0f) {
        bodies_.sleeping[id.index] = 0;
        bodies_.sleepTimer[id.index] = 0.0f;
    }
}

void PhysicsWorld::applyForce(BodyId id, const Vec3& force) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] != MotionType::Dynamic) return;
    bodies_.forceX[id.index] += force.x;
    bodies_.forceY[id.index] += force.y;
    bodies_.forceZ[id.index] += force.z;
    if (force.lengthSq() > 0.0f) wakeBody(id);
}

void PhysicsWorld::applyTorque(BodyId id, const Vec3& torque) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] != MotionType::Dynamic) return;
    bodies_.torqueX[id.index] += torque.x;
    bodies_.torqueY[id.index] += torque.y;
    bodies_.torqueZ[id.index] += torque.z;
    if (torque.lengthSq() > 0.0f) wakeBody(id);
}

void PhysicsWorld::applyImpulse(BodyId id, const Vec3& impulse) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] != MotionType::Dynamic) return;
    const float im = bodies_.invMass[id.index];
    bodies_.velX[id.index] += impulse.x * im;
    bodies_.velY[id.index] += impulse.y * im;
    bodies_.velZ[id.index] += impulse.z * im;
    if (impulse.lengthSq() > 0.0f) wakeBody(id);
}

void PhysicsWorld::applyImpulseAtPoint(BodyId id, const Vec3& impulse, const WorldPos& worldPoint) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] != MotionType::Dynamic) return;
    applyImpulse(id, impulse);
    const Vec3 r = (worldPoint - bodies_.positionAt(id.index)).toFloat();
    const Vec3 dw = bodies_.worldInvInertia[id.index] * r.cross(impulse);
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

void PhysicsWorld::setConstraintHooks(
    std::function<void(std::vector<std::pair<uint32_t, uint32_t>>&)> collectPairs,
    SubstepConstraintHooks hooks) {
    collectConstraintPairs_ = std::move(collectPairs);
    constraintHooks_ = std::move(hooks);
    hasConstraintHooks_ = true;
}

void PhysicsWorld::syncBodyToBroadPhase(uint32_t idx) {
    if (!bodies_.alive[idx]) return;
    const BodyId id = bodies_.idAt(idx);
    const WorldTransform tf{bodies_.positionAt(idx), bodies_.rotationAt(idx)};
    Aabb3f localBox = Aabb3f::fromCenterExtents(Vec3::zero(), {0.01f, 0.01f, 0.01f});
    if (bodies_.shapes[idx]) {
        localBox = bodies_.shapes[idx]->localBounds();
    } else if (bodies_.complexShapes[idx]) {
        localBox = bodies_.complexShapes[idx]->localBounds();
    }
    const Aabb3d worldBox = tf.transformAabb(localBox).expanded(static_cast<double>(solverSettings_.speculativeDistance));
    const BroadPhaseLayer layer = motionToLayer(bodies_.motionType[idx]);
    broadPhase_.update(layer, id, worldBox);

    QueryBodyEntry qEntry{};
    qEntry.bodyId = id;
    qEntry.transform = tf;
    qEntry.filter = bodies_.filters[idx];
    qEntry.layer = layer;
    qEntry.simpleShape = bodies_.shapes[idx];
    qEntry.complexShape = bodies_.complexShapes[idx];
    qEntry.visibilityShape = bodies_.visibilityShapes[idx];
    queries_.upsertBody(qEntry);
}

void PhysicsWorld::step(float dt) {
    if (dt <= math::kSmallEpsilon) {
        return;
    }

    frameAllocator_.reset();
    ++stepCount_;

    if (preStepHook_) {
        preStepHook_(dt);
    }

    // 0. Continuous Collision Detection (TOI cast for fast CCD-enabled bodies)
    ccd_.resolveFastBodies(bodies_, queries_, dt, ccdSettings_);

    // 1. Advance kinematic bodies directly & update dynamic/kinematic broad-phase proxies
    const uint32_t n = bodies_.slotCount();
    for (uint32_t i = 0; i < n; ++i) {
        if (!bodies_.alive[i]) continue;
        if (bodies_.motionType[i] == MotionType::Kinematic) {
            const Vec3 v = bodies_.linearVelocityAt(i);
            const Vec3 w = bodies_.angularVelocityAt(i);
            bodies_.posX[i] += static_cast<double>(v.x * dt);
            bodies_.posY[i] += static_cast<double>(v.y * dt);
            bodies_.posZ[i] += static_cast<double>(v.z * dt);
            if (w.lengthSq() > 0.0f) {
                bodies_.setRotationAt(i, bodies_.rotationAt(i).integrate(w, dt));
            }
            syncBodyToBroadPhase(i);
        } else if (bodies_.motionType[i] == MotionType::Dynamic && !bodies_.sleeping[i]) {
            const WorldTransform tf{bodies_.positionAt(i), bodies_.rotationAt(i)};
            Aabb3f localBox = bodies_.shapes[i] ? bodies_.shapes[i]->localBounds()
                                                : Aabb3f::fromCenterExtents(Vec3::zero(), {0.01f, 0.01f, 0.01f});
            const Aabb3d worldBox = tf.transformAabb(localBox).expanded(static_cast<double>(solverSettings_.speculativeDistance));
            const Vec3d disp = Vec3d(bodies_.linearVelocityAt(i)) * static_cast<double>(dt);
            broadPhase_.update(BroadPhaseLayer::Dynamic, bodies_.idAt(i), worldBox, disp);
        }
    }

    // 2. Broad-phase overlapping pairs (deterministically sorted)
    broadPhase_.computeOverlappingPairs(broadPhasePairs_);

    // 3. Parallel Narrow-Phase into per-worker buffers
    const size_t workers = jobSystem_->workerCount();
    if (threadManifolds_.size() < workers) {
        threadManifolds_.resize(workers);
    }
    for (auto& tm : threadManifolds_) {
        tm.clear();
    }

    jobSystem_->parallelFor(broadPhasePairs_.size(), 16, [this](size_t begin, size_t end, size_t workerIdx) {
        auto& out = threadManifolds_[workerIdx < threadManifolds_.size() ? workerIdx : 0];
        for (size_t p = begin; p < end; ++p) {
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

            const Shape* sA = bodies_.shapes[iA] ? bodies_.shapes[iA].get() : bodies_.complexShapes[iA].get();
            const Shape* sB = bodies_.shapes[iB] ? bodies_.shapes[iB].get() : bodies_.complexShapes[iB].get();
            if (!sA || !sB) continue;

            // Compute collision in pair-local LWC frame centered at body A's WorldPos!
            const IslandFrame pairFrame{bodies_.positionAt(iA)};
            const Transform tfA{Vec3::zero(), bodies_.rotationAt(iA)};
            const Transform tfB{pairFrame.toLocal(bodies_.positionAt(iB)), bodies_.rotationAt(iB)};

            const size_t startIdx = out.size();
            collideShapes(*sA, tfA, *sB, tfB, solverSettings_.speculativeDistance, out);

            const auto& matA = bodies_.materials[iA];
            const auto& matB = bodies_.materials[iB];
            const float combinedFriction = math::safeSqrt(matA.friction * matB.friction);
            const float combinedRestitution = math::max(matA.restitution, matB.restitution);
            const float combinedThresh = math::min(matA.restitutionThreshold, matB.restitutionThreshold);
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
    });

    // Merge & canonically sort manifolds (guarantees 1-thread == N-thread bit-exactness!)
    manifolds_.clear();
    for (const auto& tm : threadManifolds_) {
        manifolds_.insert(manifolds_.end(), tm.begin(), tm.end());
    }
    std::sort(manifolds_.begin(), manifolds_.end(), [](const ContactManifold& a, const ContactManifold& b) {
        if (a.bodyA != b.bodyA) return a.bodyA < b.bodyA;
        if (a.bodyB != b.bodyB) return a.bodyB < b.bodyB;
        const uint32_t fa = a.pointCount > 0 ? a.points[0].featureId : 0u;
        const uint32_t fb = b.pointCount > 0 ? b.points[0].featureId : 0u;
        return fa < fb;
    });

    // 4. Collect constraint pairs & build deterministic islands
    constraintPairs_.clear();
    if (hasConstraintHooks_ && collectConstraintPairs_) {
        collectConstraintPairs_(constraintPairs_);
    }
    const size_t activeIslandCount = islandBuilder_.build(bodies_, manifolds_, constraintPairs_, islands_);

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
        hasConstraintHooks_ ? &constraintHooks_ : nullptr);

    if (postStepHook_) {
        postStepHook_(dt);
    }

    // 6. Sync moved dynamic bodies back to BroadPhase + SceneQueries
    for (uint32_t i = 0; i < n; ++i) {
        if (!bodies_.alive[i] || bodies_.motionType[i] != MotionType::Dynamic || bodies_.sleeping[i]) {
            continue;
        }
        syncBodyToBroadPhase(i);
    }

    // 7. Dispatch contact events (if listener registered)
    if (contactListener_) {
        dispatchContactEvents();
    }

    // 8. Publish lock-free read snapshot for Cyveyl
    bodies_.publishSnapshot(stepCount_);
}

void PhysicsWorld::dispatchContactEvents() {
    curContactPairKeys_.clear();
    for (const auto& m : manifolds_) {
        if (m.pointCount == 0) continue;
        const uint64_t key = makePairKey(m.bodyA, m.bodyB);
        curContactPairKeys_.push_back(key);

        ContactEvent ev{};
        ev.bodyA = m.bodyA;
        ev.bodyB = m.bodyB;
        ev.normal = m.normal;
        ev.isTrigger = m.isTrigger;
        ev.worldPoint = bodies_.positionAt(m.indexA) + Vec3d(bodies_.rotationAt(m.indexA).rotate(m.points[0].localPointA));
        float totalImp = 0.0f;
        for (uint8_t p = 0; p < m.pointCount; ++p) {
            totalImp += m.points[p].normalImpulse;
        }
        ev.normalImpulse = totalImp;
        const Vec3 relV = bodies_.linearVelocityAt(m.indexB) - bodies_.linearVelocityAt(m.indexA);
        ev.approachSpeed = math::abs(relV.dot(m.normal));

        const bool existed = std::binary_search(prevContactPairKeys_.begin(), prevContactPairKeys_.end(), key);
        if (existed) {
            contactListener_->onContactPersisted(ev);
        } else {
            contactListener_->onContactAdded(ev);
        }
    }

    std::sort(curContactPairKeys_.begin(), curContactPairKeys_.end());
    curContactPairKeys_.erase(std::unique(curContactPairKeys_.begin(), curContactPairKeys_.end()), curContactPairKeys_.end());

    // Detect removed pairs
    for (uint64_t prevKey : prevContactPairKeys_) {
        if (!std::binary_search(curContactPairKeys_.begin(), curContactPairKeys_.end(), prevKey)) {
            contactListener_->onContactRemoved(BodyId::invalid(), BodyId::invalid());
        }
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
        const WorldTransform tf{bodies_.positionAt(i), bodies_.rotationAt(i)};
        const Shape* s = bodies_.shapes[i] ? bodies_.shapes[i].get() : bodies_.complexShapes[i].get();
        if (!s) continue;
        const uint32_t color = (bodies_.motionType[i] == MotionType::Static)
            ? 0xFF888888u
            : (bodies_.sleeping[i] ? 0xFF44AAFFu : 0xFF44FF44u);
        renderer.drawAabb(tf.transformAabb(s->localBounds()), color);
    }
}

} // namespace cyphys
