#include <CyInsightLib/Macros.hpp>
#include "cyphys/world/PhysicsWorld.h"
#include "cyphys/core/Hash.h"
#include "core/SlotScan.h"
#include "core/Timestep.h"

#include <algorithm>
#include <cmath>

namespace cyphys {

namespace {

CYI_VALUE_DEFINE(TraceBodies, "Cyphys bodies", "bodies", UInt64);
CYI_VALUE_DEFINE(TracePairs, "Cyphys broad-phase pairs", "pairs", UInt64);
CYI_VALUE_DEFINE(TraceContacts, "Cyphys contact manifolds", "manifolds", UInt64);
CYI_VALUE_DEFINE(TraceIslands, "Cyphys active islands", "islands", UInt64);

constexpr uint32_t kWorldState = 0x444C5257u; // "WRLD"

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
      gravityAsleep_(config.gravity),
      solverSettings_(config.solver),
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
    heldSleepers_.reserve(256);
    stillHeld_.reserve(256);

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
    if (desc.motionType == MotionType::Static) {
        wakeSleepersNear(id.index, bodyWorldBounds(id.index)); // the others are awake, and meet them by themselves
    }
    // The read snapshot is published once per step() (publishing per creation made bulk loading O(N^2)).
    return id;
}

bool PhysicsWorld::destroyBody(BodyId id) {
    if (!bodies_.isValid(id)) {
        return false;
    }
    if (bodies_.isTrigger[id.index] == 0) {
        wakeSleepersNear(id.index, bodyWorldBounds(id.index)); // what rested on it, or against it
    }
    kinematicDestroyed_ = kinematicDestroyed_ || bodies_.motionType[id.index] == MotionType::Kinematic;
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
    wakeBody(a); // one may have rested on the other
    wakeBody(b);
}

void PhysicsWorld::removeCollisionExclusion(BodyId a, BodyId b) {
    if (!a.valid() || !b.valid()) return;
    CollisionExclusion key{};
    orderedPair(a, b, key.lo, key.hi);
    auto it = std::lower_bound(collisionExclusions_.begin(), collisionExclusions_.end(), key, lessLoHi<CollisionExclusion>);
    if (it == collisionExclusions_.end() || it->lo != key.lo || it->hi != key.hi) return;
    if (--it->refCount == 0) {
        collisionExclusions_.erase(it);
        wakeBody(a); // they may be one in the other
        wakeBody(b);
    }
}

bool PhysicsWorld::isCollisionExcluded(BodyId a, BodyId b) const noexcept {
    if (collisionExclusions_.empty()) return false;
    CollisionExclusion key{};
    orderedPair(a, b, key.lo, key.hi);
    auto it = std::lower_bound(collisionExclusions_.begin(), collisionExclusions_.end(), key, lessLoHi<CollisionExclusion>);
    return it != collisionExclusions_.end() && it->lo == key.lo && it->hi == key.hi;
}

void PhysicsWorld::loadNarrowBody(NarrowBody& out, uint32_t idx) const noexcept {
    out.posX = bodies_.posX[idx];
    out.posY = bodies_.posY[idx];
    out.posZ = bodies_.posZ[idx];
    out.rotation = bodies_.rotationAt(idx);
    out.shape = bodies_.shapes[idx] ? bodies_.shapes[idx].get() : bodies_.complexShapes[idx].get();
    const CollisionFilter& filter = bodies_.filters[idx];
    out.blockMask = filter.blockMask;
    out.overlapMask = filter.overlapMask;
    out.generation = bodies_.alive[idx] != 0 ? bodies_.generations[idx] : 0u;
    out.motionType = bodies_.motionType[idx];
    out.channel = filter.channel;
    out.sleeping = bodies_.sleeping[idx];
    out.isTrigger = bodies_.isTrigger[idx];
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

void PhysicsWorld::noteBodyChanged(uint32_t idx) {
    // Past one entry per slot, a list is no longer worth keeping: the snapshot is then written in full.
    if (snapshotChanged_.size() < bodies_.slotCount()) {
        snapshotChanged_.push_back(idx);
    } else {
        snapshotEverything_ = true;
    }
}

void PhysicsWorld::setBodyTransform(BodyId id, const cyskalyr::WorldRigidTransform& tf) {
    if (!bodies_.isValid(id)) return;
    // What rested on the body where it was, and what a static body now meets. A kinematic body is often moved this way
    // at every step, with what stands on it: the contacts tell what it leaves (noteSleepersOnKinematics).
    const bool moves = !(bodies_.positionAt(id.index) == tf.translation && bodies_.rotationAt(id.index) == tf.rotation);
    const bool wakesNeighbours = moves && bodies_.motionType[id.index] != MotionType::Kinematic && bodies_.isTrigger[id.index] == 0;
    if (wakesNeighbours) {
        wakeSleepersNear(id.index, bodyWorldBounds(id.index));
    }
    noteBodyChanged(id.index);
    bodies_.setPositionAt(id.index, tf.translation);
    bodies_.setRotationAt(id.index, tf.rotation);
    bodies_.updateWorldInertia(id.index);
    if (moves && bodies_.motionType[id.index] == MotionType::Static) {
        wakeSleepersNear(id.index, bodyWorldBounds(id.index));
    }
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
    noteBodyChanged(id.index);
    bodies_.setLinearVelocityAt(id.index, v);
    if (cyskalyr::lengthSquared(v) > 0.0f) {
        bodies_.sleeping[id.index] = 0;
        bodies_.sleepTimer[id.index] = 0.0f;
    }
}

void PhysicsWorld::setBodyAngularVelocity(BodyId id, const cyskalyr::Vec3& w) {
    if (!bodies_.isValid(id) || bodies_.motionType[id.index] == MotionType::Static) return;
    noteBodyChanged(id.index);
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
    noteBodyChanged(id.index);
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
    noteBodyChanged(id.index);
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

    noteBodyChanged(idx);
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

void PhysicsWorld::setGravity(const cyskalyr::Vec3& g) {
    gravity_ = g;
    const float tolerance = (cyskalyr::max)(0.05f * cyskalyr::length(gravityAsleep_), 1.0f); // cm/s^2
    if (cyskalyr::length(g - gravityAsleep_) <= tolerance) return;
    gravityAsleep_ = g;
    for (uint32_t i = 0; i < bodies_.slotCount(); ++i) {
        if (bodies_.alive[i] && bodies_.motionType[i] == MotionType::Dynamic && bodies_.sleeping[i] != 0) {
            wakeBody(bodies_.idAt(i));
        }
    }
}

cyskalyr::DAabb PhysicsWorld::bodyWorldBounds(uint32_t idx) const noexcept {
    const cyskalyr::WorldRigidTransform tf{bodies_.positionAt(idx), bodies_.rotationAt(idx)};
    return cyskalyr::inflated(cyskalyr::transformed(tf, bodyLocalBounds(idx)), static_cast<double>(solverSettings_.speculativeDistance));
}

void PhysicsWorld::wakeSleepersNear(uint32_t idx, const cyskalyr::DAabb& box) {
    // Bodies already awake are left alone, their sleep timers included: only a body asleep has missed something.
    broadPhase_.queryAabb(layerBit(BroadPhaseLayer::Dynamic), box, [this, idx, &box](BodyId other) {
        const uint32_t i = other.index;
        if (i == idx || !bodies_.isValid(other) || bodies_.motionType[i] != MotionType::Dynamic || bodies_.sleeping[i] == 0) {
            return;
        }
        if (cyskalyr::overlaps(box, bodyWorldBounds(i))) { // the proxies are wider than the bodies
            wakeBody(other);
        }
    });
}

void PhysicsWorld::noteSleepersOnKinematics() {
    heldSleepers_.clear();
    const auto asleep = [this](BodyId id) {
        return bodies_.isValid(id) && bodies_.motionType[id.index] == MotionType::Dynamic && bodies_.sleeping[id.index] != 0;
    };
    const auto carries = [this](BodyId id) { // or did: a body destroyed since is no longer there to say
        return !bodies_.isValid(id) || bodies_.motionType[id.index] == MotionType::Kinematic;
    };
    const auto note = [&](BodyId a, BodyId b) {
        const bool aSleeps = asleep(a);
        if (!(aSleeps ? carries(b) : asleep(b) && carries(a))) return;
        ContactPairKey key{};
        orderedPair(a, b, key.lo, key.hi);
        key.a = aSleeps ? b : a;
        key.b = aSleeps ? a : b;
        heldSleepers_.push_back(key);
    };
    for (const ContactManifold& m : manifolds_) {
        if (!m.isTrigger && m.pointCount != 0) note(m.bodyA, m.bodyB);
    }
    for (const BroadPhasePair& touch : restoredTouches_) {
        note(touch.a, touch.b);
    }
}

cyskalyr::WorldRigidTransform PhysicsWorld::kinematicPoseAfter(uint32_t idx, float dt) const noexcept {
    const cyskalyr::Vec3 v = bodies_.linearVelocityAt(idx);
    const cyskalyr::Vec3 w = bodies_.angularVelocityAt(idx);
    cyskalyr::WorldRigidTransform pose{bodies_.positionAt(idx), bodies_.rotationAt(idx)};
    pose.translation.x += static_cast<double>(v.x * dt);
    pose.translation.y += static_cast<double>(v.y * dt);
    pose.translation.z += static_cast<double>(v.z * dt);
    if (cyskalyr::lengthSquared(w) > 0.0f) {
        pose.rotation = cyskalyr::integrateRotation(pose.rotation, w, dt);
    }
    return pose;
}

bool PhysicsWorld::outrunsContacts(uint32_t idx, float dt) const noexcept {
    const cyskalyr::Aabb box = bodyLocalBounds(idx);
    const float reach = cyskalyr::length(cyskalyr::abs(box.center()) + box.extents());
    const float way = (cyskalyr::length(bodies_.linearVelocityAt(idx)) + cyskalyr::length(bodies_.angularVelocityAt(idx)) * reach) * dt;
    return way > solverSettings_.speculativeDistance;
}

bool PhysicsWorld::hasRoomAhead(uint32_t idx, float dt) const noexcept {
    if (!kinematicRoomKnown_ || idx >= kinematicRoom_.size()) return false;
    const cyskalyr::Aabb box = bodyLocalBounds(idx);
    const float reach = cyskalyr::length(cyskalyr::abs(box.center()) + box.extents());
    const cyskalyr::Vec3 move = bodies_.linearVelocityAt(idx) * dt;
    // Turning moves no point of the body by more than this. The slack is far above the rounding of the bounds.
    const float turn = cyskalyr::length(bodies_.angularVelocityAt(idx)) * reach * dt;
    const float slack = 1e-3f + 1e-5f * (reach + turn + cyskalyr::length(move));
    // step() asks for the contact distance around where the body stands too, not only for where it goes.
    const float standing = solverSettings_.speculativeDistance + slack;
    const float around = turn + slack;
    const auto fits = [standing, around](float way, float below, float above) noexcept {
        return standing <= below && standing <= above && around - way <= below && around + way <= above;
    };
    const KinematicRoom& room = kinematicRoom_[idx];
    return fits(move.x, room.below.x, room.above.x) && fits(move.y, room.below.y, room.above.y)
        && fits(move.z, room.below.z, room.above.z);
}

bool PhysicsWorld::collideOnArrival(const NarrowBody& bA, const NarrowBody& bB, uint32_t moved, bool movedIsA, float dt,
                                    std::vector<ContactManifold>& out) const {
    if (!outrunsContacts(moved, dt)) return false;
    const cyskalyr::WorldRigidTransform arrival = kinematicPoseAfter(moved, dt);
    const cyskalyr::DVec3 posA = movedIsA ? arrival.translation : cyskalyr::DVec3{bA.posX, bA.posY, bA.posZ};
    const cyskalyr::DVec3 posB = movedIsA ? cyskalyr::DVec3{bB.posX, bB.posY, bB.posZ} : arrival.translation;
    const cyskalyr::RigidTransform tfA{cyskalyr::Vec3::zero(), movedIsA ? arrival.rotation : bA.rotation};
    const cyskalyr::RigidTransform tfB{cyskalyr::toCameraRelative(posB, posA), movedIsA ? bB.rotation : arrival.rotation};
    const size_t first = out.size();
    uint32_t cache = 0; // the one of the pair is for the poses the step begins with
    collideShapes(*bA.shape, tfA, *bB.shape, tfB, solverSettings_.speculativeDistance, out, cache);

    // The solver starts from the beginning of the step: every point gets the gap there was, which the way of the
    // kinematic body closes. No gap means that it came from another side, or went past the middle of the other body:
    // these points would push it the wrong way.
    const cyskalyr::Vec3 way = bodies_.linearVelocityAt(moved) * dt;
    const cyskalyr::Vec3 turn = bodies_.angularVelocityAt(moved) * dt;
    const cyskalyr::Quat rotation = bodies_.rotationAt(moved);
    size_t kept = first;
    for (size_t i = first; i < out.size(); ++i) {
        ContactManifold& m = out[i];
        bool apart = true;
        for (uint8_t p = 0; p < m.pointCount; ++p) {
            ContactPoint& cp = m.points[p];
            const cyskalyr::Vec3 arm = cyskalyr::rotate(rotation, movedIsA ? cp.localPointA : cp.localPointB);
            const float closed = cyskalyr::dot(way + cyskalyr::cross(turn, arm), m.normal);
            cp.separation += movedIsA ? closed : -closed;
            apart = apart && cp.separation > 0.0f;
        }
        if (!apart) continue;
        if (kept != i) out[kept] = m;
        ++kept;
    }
    out.resize(kept);
    return kept != first;
}

void PhysicsWorld::moveKinematics(float dt, const std::vector<uint32_t>* moving) {
    CYI_SCOPE("Cyphys/World/kinematics");
    const auto queryLock = queries_.lockForWrite();
    kinematicRoomKnown_ = true; // each of them is brought up to date here
    const size_t count = moving != nullptr ? moving->size() : bodies_.slotCount();
    for (size_t k = 0; k < count; ++k) {
        const uint32_t i = moving != nullptr ? (*moving)[k] : static_cast<uint32_t>(k);
        if (!bodies_.alive[i] || bodies_.motionType[i] != MotionType::Kinematic) continue;
        const cyskalyr::WorldRigidTransform pose = kinematicPoseAfter(i, dt);
        bodies_.setPositionAt(i, pose.translation);
        if (cyskalyr::lengthSquared(bodies_.angularVelocityAt(i)) > 0.0f) {
            bodies_.setRotationAt(i, pose.rotation);
        }
        // Once the pair tree is due for a rebuild, which comes before the next search, enlarging is enough.
        syncBodyToPairTree(i, cyskalyr::DVec3(bodies_.linearVelocityAt(i)) * static_cast<double>(dt), broadPhase_.dynamicRebuildDue(0));
        syncBodyToQueries(i, true);
    }
}

void PhysicsWorld::wakeSleepersLeftBehind() {
    if (heldSleepers_.empty()) return;
    std::sort(heldSleepers_.begin(), heldSleepers_.end());
    stillHeld_.clear();
    for (const ContactManifold& m : manifolds_) {
        if (m.isTrigger || m.pointCount == 0) continue;
        ContactPairKey key{};
        orderedPair(m.bodyA, m.bodyB, key.lo, key.hi);
        if (std::binary_search(heldSleepers_.begin(), heldSleepers_.end(), key)) {
            stillHeld_.push_back(key);
        }
    }
    std::sort(stillHeld_.begin(), stillHeld_.end());
    for (const ContactPairKey& held : heldSleepers_) {
        if (!std::binary_search(stillHeld_.begin(), stillHeld_.end(), held) && isBodySleeping(held.b)) {
            wakeBody(held.b);
        }
    }
}

void PhysicsWorld::notifyShapeBoundsChanged(BodyId id) {
    if (!bodies_.isValid(id)) return;
    if (bodies_.motionType[id.index] != MotionType::Kinematic && bodies_.isTrigger[id.index] == 0) {
        // Its surface may have left them, or come to them: where it was (its proxy still says it) and where it is.
        wakeBody(id);
        wakeSleepersNear(id.index, cyskalyr::merged(broadPhase_.fatBounds(id), bodyWorldBounds(id.index)));
    }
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
    if (bodies_.motionType[idx] == MotionType::Kinematic) {
        if (kinematicRoom_.size() <= idx) kinematicRoom_.resize(bodies_.slotCount());
        const cyskalyr::DAabb fat = broadPhase_.fatBounds(id);
        kinematicRoom_[idx] = {cyskalyr::Vec3(worldBox.lower - fat.lower), cyskalyr::Vec3(fat.upper - worldBox.upper)};
    }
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
    if (!isTimestep(dt)) {
        CYI_LOG(Warning, "Cyphys/World", "Ignored invalid timestep");
        return;
    }

    frameAllocator_.reset();
    ++stepCount_;
    CYI_VALUE_SET(TraceBodies, bodies_.activeCount());

    if (preStepHook_) {
        preStepHook_(dt);
    }

    // The bodies that can move, in slot order (awake dynamic, kinematic). When they are few, the loops below go
    // through them instead of every slot, and the bodies asleep cost next to nothing: same bodies, same order,
    // same results. When more than one body in four can move, the loops go through every slot as they always
    // did: the lists would save little, and filling them on this thread takes from the workers the cache lines
    // they have just written.
    bodies_.collectMoving(movingBefore_);
    const bool sparse = movingBefore_.size() * kSparseWorldRatio <= bodies_.activeCount();

    // 0. Continuous Collision Detection (TOI cast for fast CCD-enabled bodies)
    ccdWoken_.clear();
    ccd_.resolveFastBodies(bodies_, queries_, dt, ccdSettings_, nullptr, sparse ? &movingBefore_ : nullptr, &ccdWoken_);
    if (sparse && !ccdWoken_.empty()) {
        bodies_.collectMoving(movingBefore_); // an impact woke sleeping bodies: they move too
    }

    // 1. Every proxy was refreshed at the end of the previous step, or when the body was moved by hand; only CCD
    //    bodies, whose pose may just have moved to their TOI, need a resync. The kinematic bodies are still where the
    //    step begins, as the dynamic ones: they move during the solve, and are put at their new pose after it.
    const uint32_t n = bodies_.slotCount();
    bool kinematics = false;
    {
    CYI_SCOPE("Cyphys/World/prepareProxies");
    const auto queryLock = queries_.lockForWrite();
    // Static trees changed by many insertions or removals are rebuilt top-down (same results, faster).
    broadPhase_.optimize(false);
    queries_.optimizeBroadPhase(false);
    bool lookAtSleepers = kinematicDestroyed_;
    kinematicDestroyed_ = false;
    const uint32_t* const beforeSlots = sparse ? movingBefore_.data() : nullptr;
    const size_t beforeCount = sparse ? movingBefore_.size() : n;
    kinematicWays_.clear();
    for (size_t k = 0; k < beforeCount; ++k) {
        const uint32_t i = beforeSlots != nullptr ? beforeSlots[k] : static_cast<uint32_t>(k);
        if (!bodies_.alive[i]) continue;
        if (bodies_.motionType[i] == MotionType::Kinematic) {
            kinematics = true;
            if (!hasRoomAhead(i, dt) && outrunsContacts(i, dt)) { // the pairs of where it goes too
                const cyskalyr::DAabb ahead = cyskalyr::transformed(kinematicPoseAfter(i, dt), bodyLocalBounds(i));
                const cyskalyr::DAabb way = cyskalyr::inflated(cyskalyr::merged(bodyWorldBounds(i), ahead),
                                                               static_cast<double>(solverSettings_.speculativeDistance));
                if (broadPhase_.needsUpdate(motionToLayer(MotionType::Kinematic), bodies_.idAt(i), way)) {
                    kinematicWays_.push_back({i, way});
                }
            }
        } else if (bodies_.motionType[i] == MotionType::Dynamic && !bodies_.sleeping[i] && bodies_.ccdEnabled[i]) {
            syncBodyToBroadPhase(i, cyskalyr::DVec3(bodies_.linearVelocityAt(i)) * static_cast<double>(dt), true);
        }
    }
    // The pair tree is rebuilt before the search when enough of its leaves have changed: these are then only enlarged
    // in place, as in syncTrees. Same leaves, same pairs, without the reinsertions.
    const bool enlargeWays = !kinematicWays_.empty() && broadPhase_.dynamicRebuildDue(kinematicWays_.size());
    for (const KinematicWay& way : kinematicWays_) {
        broadPhase_.update(motionToLayer(MotionType::Kinematic), bodies_.idAt(way.slot), way.bounds,
                           cyskalyr::DVec3(bodies_.linearVelocityAt(way.slot)) * static_cast<double>(dt), enlargeWays);
    }
    heldSleepers_.clear();
    if (lookAtSleepers || kinematics) {
        noteSleepersOnKinematics();
    }
    restoredTouches_.clear();
    }

    // Sleeping dynamic proxies are flagged inactive so sleeping-vs-sleeping / sleeping-vs-static pairs are
    // skipped by the pair search. Synced here, right before the search, so wakes from any source
    // (wakeBody, setters, islands of the previous step) are honoured. Kinematic bodies too: one made from a
    // sleeping dynamic body would stay inactive and go through the sleepers it should push.
    if (broadPhaseActive_.size() < n) {
        broadPhaseActive_.resize(n, 1);
    }
    activeOutdated_.clear();
    {
        const uint8_t* const live = bodies_.alive.data();
        const MotionType* const type = bodies_.motionType.data();
        const uint8_t* const asleep = bodies_.sleeping.data();
        const uint8_t* const active = broadPhaseActive_.data();
        collectSlots(n, activeOutdated_, [live, type, asleep, active](uint32_t i) noexcept {
            const uint8_t awake = static_cast<uint8_t>(asleep[i] == 0);
            return static_cast<uint8_t>(static_cast<uint8_t>(live[i] != 0) & static_cast<uint8_t>(type[i] != MotionType::Static)
                                        & static_cast<uint8_t>(active[i] != awake));
        });
    }
    for (const uint32_t i : activeOutdated_) {
        const uint8_t active = bodies_.sleeping[i] ? 0 : 1;
        broadPhaseActive_[i] = active;
        broadPhase_.setActive(bodies_.idAt(i), active != 0);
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
    // One separating-axis cache word per pair, kept by the broad phase with the pair (each pair is owned by the
    // single invocation that handles its chunk).
    // The captures sit in one struct taken by reference: std::function then keeps the lambda in place on every
    // standard library (libstdc++ allocates beyond 16 bytes), and a step allocates nothing.
    const struct { size_t pairCount; uint32_t* pairCache; uint32_t slots; bool exclusions; float dt; } narrow{
        pairCount, broadPhase_.pairCacheData(), n, !collisionExclusions_.empty(), dt};
    if (narrowBodies_.size() < n) {
        narrowBodies_.resize((std::max)(static_cast<size_t>(n), narrowBodies_.size() * 2));
        narrowFresh_.resize(narrowBodies_.size(), 0);
    }
    const bool loadMoving = sparse && pairCount != 0 && !movingBefore_.empty();
    if (loadMoving) {
        if (narrowFreshEverySlot_) {
            // The last step that came here went through every slot and left its flags behind.
            std::fill(narrowFresh_.begin(), narrowFresh_.end(), uint8_t{0});
            narrowFreshEverySlot_ = false;
        }
        jobSystem_->parallelFor(movingBefore_.size(), 1024, [this](size_t first, size_t last, size_t) {
            for (size_t k = first; k < last; ++k) {
                const uint32_t i = movingBefore_[k];
                narrowFresh_[i] = 1;
                loadNarrowBody(narrowBodies_[i], i);
            }
        });
    } else if (!sparse && pairCount != 0) {
        narrowFreshEverySlot_ = true;
        jobSystem_->parallelFor(n, 1024, [this](size_t first, size_t last, size_t) {
            for (size_t k = first; k < last; ++k) {
                const uint32_t i = static_cast<uint32_t>(k);
                const bool moves = bodies_.alive[i] != 0
                    && (bodies_.motionType[i] == MotionType::Kinematic
                        || (bodies_.motionType[i] == MotionType::Dynamic && bodies_.sleeping[i] == 0));
                narrowFresh_[i] = moves ? 1 : 0;
                if (moves) loadNarrowBody(narrowBodies_[i], i);
            }
        });
    }
    jobSystem_->parallelFor(chunkCount, 1, [this, &narrow](size_t chunkFirst, size_t chunkLast, size_t /*workerIdx*/) {
        CYI_SCOPE("Cyphys/World/narrowPhase");
        for (size_t chunk = chunkFirst; chunk < chunkLast; ++chunk) {
            const size_t chunkBegin = chunk * kNarrowPhaseGrain;
            const size_t chunkEnd = (std::min)(narrow.pairCount, chunkBegin + kNarrowPhaseGrain);
            auto& out = chunkManifolds_[chunk];
            for (size_t p = chunkBegin; p < chunkEnd; ++p) {
                const BodyId idA = broadPhasePairs_[p].a;
                const BodyId idB = broadPhasePairs_[p].b;
                const uint32_t iA = idA.index;
                const uint32_t iB = idB.index;
                if (!idA.valid() || !idB.valid() || iA >= narrow.slots || iB >= narrow.slots) continue;
                NarrowBody loadedA, loadedB;
                if (narrowFresh_[iA] == 0) loadNarrowBody(loadedA, iA);
                if (narrowFresh_[iB] == 0) loadNarrowBody(loadedB, iB);
                const NarrowBody& bA = narrowFresh_[iA] != 0 ? narrowBodies_[iA] : loadedA;
                const NarrowBody& bB = narrowFresh_[iB] != 0 ? narrowBodies_[iB] : loadedB;
                if (bA.generation != idA.generation || bB.generation != idB.generation) continue; // not alive

                if (bA.sleeping && bB.sleeping) continue;
                if (bA.motionType != MotionType::Dynamic && bB.motionType != MotionType::Dynamic
                    && !(bA.isTrigger && bB.motionType == MotionType::Kinematic)
                    && !(bB.isTrigger && bA.motionType == MotionType::Kinematic)) {
                    continue; // nothing to solve, and no trigger to tell that a kinematic body is in it
                }

                const auto response = CollisionFilter::evaluatePair(
                    CollisionFilter{bA.channel, bA.blockMask, bA.overlapMask},
                    CollisionFilter{bB.channel, bB.blockMask, bB.overlapMask});
                if (response == CollisionResponse::Ignore) continue;
                if (narrow.exclusions && isCollisionExcluded(idA, idB)) continue;

                const Shape* sA = bA.shape;
                const Shape* sB = bB.shape;
                if (!sA || !sB) continue;

                // Compute collision in pair-local LWC frame centered at body A's cyskalyr::DVec3!
                const cyskalyr::DVec3 pairOrigin{bA.posX, bA.posY, bA.posZ};
                const cyskalyr::RigidTransform tfA{cyskalyr::Vec3::zero(), bA.rotation};
                const cyskalyr::RigidTransform tfB{
                    cyskalyr::toCameraRelative(cyskalyr::DVec3{bB.posX, bB.posY, bB.posZ}, pairOrigin), bB.rotation};

                const size_t startIdx = out.size();
                collideShapes(*sA, tfA, *sB, tfB, solverSettings_.speculativeDistance, out, narrow.pairCache[p]);
                const bool trigger = (response == CollisionResponse::Overlap) || (bA.isTrigger != 0) || (bB.isTrigger != 0);
                if (out.size() == startIdx) {
                    const bool movedA = bA.motionType == MotionType::Kinematic;
                    if (trigger || movedA == (bB.motionType == MotionType::Kinematic)) continue;
                    if (!collideOnArrival(bA, bB, movedA ? iA : iB, movedA, narrow.dt, out)) continue;
                }

                const auto& matA = bodies_.materials[iA];
                const auto& matB = bodies_.materials[iB];
                const float frictionProduct = matA.friction * matB.friction;
                const float combinedFriction = (frictionProduct > 0.0f) ? cyskalyr::sqrt(frictionProduct) : 0.0f;
                const float combinedRestitution = (cyskalyr::max)(matA.restitution, matB.restitution);
                const float combinedThresh = (cyskalyr::min)(matA.restitutionThreshold, matB.restitutionThreshold);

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

    if (loadMoving) {
        for (const uint32_t i : movingBefore_) {
            narrowFresh_[i] = 0;
        }
    }

    {
        CYI_SCOPE("Cyphys/World/mergeContacts");
        // Merge chunks in order (deterministic for 1..N threads): every chunk copies its manifolds to its place
        // in the list, known from the sizes of the chunks before it.
        if (chunkOffsets_.size() < chunkCount + 1) {
            chunkOffsets_.resize((std::max)(chunkCount + 1, chunkOffsets_.size() * 2));
        }
        size_t total = 0;
        for (size_t c = 0; c < chunkCount; ++c) {
            chunkOffsets_[c] = total;
            total += chunkManifolds_[c].size();
        }
        if (manifolds_.capacity() < total) {
            manifolds_.clear(); // nothing to move: every manifold is copied below
            manifolds_.reserve((std::max)(total, manifolds_.capacity() * 2));
        }
        manifolds_.resize(total);
        jobSystem_->parallelFor(chunkCount, 16, [this](size_t chunkFirst, size_t chunkLast, size_t) {
            for (size_t c = chunkFirst; c < chunkLast; ++c) {
                const auto& cm = chunkManifolds_[c];
                std::copy(cm.begin(), cm.end(), manifolds_.begin() + static_cast<std::ptrdiff_t>(chunkOffsets_[c]));
            }
        });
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
    const size_t activeIslandCount =
        islandBuilder_.build(bodies_, manifolds_, constraintPairs_, islands_, sparse ? &movingBefore_ : nullptr);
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

    if (kinematics) {
        moveKinematics(dt, sparse ? &movingBefore_ : nullptr);
    }

    // An island falls asleep as a whole.
    fellAsleep_.clear();
    for (size_t i = 0; i < activeIslandCount; ++i) {
        const Island& island = islands_[i];
        if (!island.allSleeping && !island.bodyIndices.empty() && bodies_.sleeping[island.bodyIndices.front()] != 0) {
            fellAsleep_.insert(fellAsleep_.end(), island.bodyIndices.begin(), island.bodyIndices.end());
        }
    }

    // After the solve: the pair search of this step did not look at what else holds these bodies.
    wakeSleepersLeftBehind();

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
        // The solve woke some bodies and put others to sleep: in a world mostly asleep, the bodies that can move
        // are listed again.
        if (sparse) {
            movingAfterPrevious_.swap(movingAfter_);
            bodies_.collectMoving(movingAfter_);
        }
        const struct { const uint32_t* slots; } sync{sparse ? movingAfter_.data() : nullptr};
        const size_t movingCount = sparse ? movingAfter_.size() : n;
        if (syncFlags_.size() < movingCount) {
            syncFlags_.resize(movingCount);
        }
        if (movingCount != 0) jobSystem_->parallelFor(movingCount, 256, [this, &sync](size_t first, size_t last, size_t) {
            for (size_t k = first; k < last; ++k) {
                const uint32_t i = sync.slots != nullptr ? sync.slots[k] : static_cast<uint32_t>(k);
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
                syncFlags_[k] = flags;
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
        for (size_t k = 0; k < movingCount; ++k) {
            leavingPairs += (syncFlags_[k] & kSyncBroadPhase) != 0 ? 1u : 0u;
            leavingQueries += (syncFlags_[k] & kSyncQueryTree) != 0 ? 1u : 0u;
        }
        const bool rebuildPairs = leavingPairs != 0 && broadPhase_.dynamicRebuildDue(leavingPairs);
        const bool rebuildQueries = leavingQueries != 0 && queries_.dynamicRebuildDue(leavingQueries);
        // The pair tree and the query trees share nothing: each is updated in body order by its own task, so
        // both see the same sequence of updates as a single loop would give them.
        const struct { const uint32_t* slots; size_t count; float dt; bool rebuildPairs; bool rebuildQueries; } trees{
            sync.slots, movingCount, dt, rebuildPairs, rebuildQueries};
        const auto syncTrees = [this, &trees](size_t first, size_t last, size_t) {
            for (size_t task = first; task < last; ++task) {
                const bool pairTree = task == 0;
                const uint8_t mask = pairTree ? (kSyncBroadPhase | kSyncQueryEntry) : (kSyncQueryTree | kSyncQueryEntry);
                for (size_t k = 0; k < trees.count; ++k) {
                    const uint8_t flags = syncFlags_[k];
                    if ((flags & mask) == 0) continue;
                    const uint32_t i = trees.slots != nullptr ? trees.slots[k] : static_cast<uint32_t>(k);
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
        };
        // Nothing moves, nothing to update: no worker is woken for a world asleep.
        if (movingCount != 0) {
            jobSystem_->parallelFor(2, 1, syncTrees);
        }
        // The bodies this step put to sleep moved in it for the last time.
        for (const uint32_t i : fellAsleep_) {
            if (bodies_.sleeping[i] != 0) syncBodyToBroadPhase(i, cyskalyr::DVec3::zero(), true);
        }
        }
    }

    // 7. Dispatch contact events (if listener registered)
    if (contactListener_) {
        dispatchContactEvents();
    }

    // 8. Publish lock-free read snapshot for Cyveyl
    //    Only the entries of the bodies that changed since the last snapshot are rewritten: those that could move
    //    before or after the solve (and after the previous one, should a body have been put to sleep behind the
    //    world's back), those of the islands solved, which a step may wake and put back to sleep, and those
    //    changed through the API. With many of them, or after direct access to the body arrays, all are; so are
    //    they when this step or the previous one had no lists.
    {
        CYI_SCOPE("Cyphys/World/publishSnapshot");
        if (!sparse || !previousStepSparse_ || snapshotEverything_
            || movingAfter_.size() * kSparseWorldRatio > bodies_.activeCount()) {
            bodies_.publishSnapshot(stepCount_);
        } else {
            const auto append = [this](const std::vector<uint32_t>& slots) {
                snapshotChanged_.insert(snapshotChanged_.end(), slots.begin(), slots.end());
            };
            append(movingAfterPrevious_);
            append(movingBefore_);
            append(movingAfter_);
            for (size_t i = 0; i < activeIslandCount; ++i) {
                if (!islands_[i].allSleeping) append(islands_[i].bodyIndices);
            }
            bodies_.publishSnapshot(stepCount_, snapshotChanged_);
        }
        snapshotChanged_.clear();
        snapshotEverything_ = false;
        previousStepSparse_ = sparse;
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

            // The listener may leave during any of its calls: the pairs are still followed, for the next one.
            if (contactListener_ != nullptr) {
                const bool existed = std::binary_search(prevContactPairKeys_.begin(), prevContactPairKeys_.end(), key);
                if (existed) {
                    contactListener_->onContactPersisted(ev);
                } else {
                    contactListener_->onContactAdded(ev);
                }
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
        if (contactListener_ != nullptr) {
            contactListener_->onContactRemoved(prevKey.a, prevKey.b);
        }
    }
    if (static_cast<std::ptrdiff_t>(curContactPairKeys_.size()) != curEnd) {
        std::sort(curContactPairKeys_.begin(), curContactPairKeys_.end());
    }
    prevContactPairKeys_.swap(curContactPairKeys_);
}

void PhysicsWorld::saveState(StateWriter& out) const {
    CYI_SCOPE("Cyphys/World/saveState");
    out.begin(kWorldState);
    out(gravity_);
    out(gravityAsleep_);
    out(stepCount_);
    out(kinematicDestroyed_);
    bodies_.saveState(out);
    out.column<uint8_t>(bodies_.slotCount(), [this](size_t i) {
        return i < broadPhaseActive_.size() ? broadPhaseActive_[i] : uint8_t{1};
    });
    broadPhase_.saveState(out);
    solver_.saveState(out);

    // The contact events under way.
    out(static_cast<uint32_t>(prevContactPairKeys_.size()));
    out.column<BodyId>(prevContactPairKeys_.size(), [this](size_t i) { return prevContactPairKeys_[i].a; });
    out.column<BodyId>(prevContactPairKeys_.size(), [this](size_t i) { return prevContactPairKeys_[i].b; });

    // Of the contacts of the last step, the next one only wants to know what the sleeping bodies touched
    // (noteSleepersOnKinematics). None falls asleep between two steps.
    const auto eachTouch = [this](auto&& visit) {
        const auto asleep = [this](BodyId id) { return bodies_.isValid(id) && bodies_.sleeping[id.index] != 0; };
        BroadPhasePair last{};
        for (const ContactManifold& m : manifolds_) {
            const BroadPhasePair pair{m.bodyA, m.bodyB};
            if (m.isTrigger || m.pointCount == 0 || pair == last || !(asleep(pair.a) || asleep(pair.b))) continue;
            last = pair;
            visit(pair);
        }
        for (const BroadPhasePair& pair : restoredTouches_) {
            if (asleep(pair.a) || asleep(pair.b)) visit(pair);
        }
    };
    uint32_t touches = 0;
    eachTouch([&touches](const BroadPhasePair&) { ++touches; });
    out(touches);
    eachTouch([&out](const BroadPhasePair& pair) { out(pair); });

    out(static_cast<uint32_t>(collisionExclusions_.size()));
    out.column<uint64_t>(collisionExclusions_.size(), [this](size_t i) { return collisionExclusions_[i].lo; });
    out.column<uint64_t>(collisionExclusions_.size(), [this](size_t i) { return collisionExclusions_[i].hi; });
    out.column<uint32_t>(collisionExclusions_.size(), [this](size_t i) { return collisionExclusions_[i].refCount; });
}

Status PhysicsWorld::restoreState(StateReader& in) {
    CYI_SCOPE("Cyphys/World/restoreState");
    if (in.begin(kWorldState)) {
        const size_t start = in.position();
        if (readState(in, false)) {
            in.rewind(start);
            (void)readState(in, true);
        }
    }
    return in.status();
}

bool PhysicsWorld::readState(StateReader& in, bool apply) {
    cyskalyr::Vec3 gravity = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 gravityAsleep = cyskalyr::Vec3::zero();
    uint64_t steps = 0;
    bool kinematicDestroyed = false;
    in(gravity);
    in(gravityAsleep);
    in(steps);
    in(kinematicDestroyed);
    const size_t bodiesAt = in.position();
    uint32_t slots = 0;
    in(slots);
    in.rewind(bodiesAt);
    if (!bodies_.readState(in, apply ? &stateChanges_ : nullptr)) return false;
    const auto active = in.array<uint8_t>(slots);
    if (!broadPhase_.readState(in, slots, apply) || !solver_.readState(in, apply)) return false;

    uint32_t keyCount = 0;
    in(keyCount);
    const auto keysA = in.array<BodyId>(keyCount);
    const auto keysB = in.array<BodyId>(keyCount);
    const auto touches = in.list<BroadPhasePair>();
    uint32_t exclusionCount = 0;
    in(exclusionCount);
    const auto exclusionsLo = in.array<uint64_t>(exclusionCount);
    const auto exclusionsHi = in.array<uint64_t>(exclusionCount);
    const auto exclusionCounts = in.array<uint32_t>(exclusionCount);
    if (!in.ok()) return false;

    const auto keyAt = [&keysA, &keysB](size_t i) {
        ContactPairKey key{};
        key.a = keysA[i];
        key.b = keysB[i];
        orderedPair(key.a, key.b, key.lo, key.hi);
        return key;
    };
    const auto exclusionAt = [&](size_t i) { return CollisionExclusion{exclusionsLo[i], exclusionsHi[i], exclusionCounts[i]}; };
    if (!apply) {
        // Both lists are searched as sorted ones.
        bool good = cyskalyr::isFinite(gravity) && cyskalyr::isFinite(gravityAsleep);
        for (size_t i = 0; good && i < active.count; ++i) {
            good = active[i] <= 1;
        }
        for (size_t i = 1; good && i < keyCount; ++i) {
            good = keyAt(i - 1) < keyAt(i);
        }
        for (size_t i = 0; good && i < exclusionCount; ++i) {
            good = exclusionCounts[i] != 0 && (i == 0 || lessLoHi(exclusionAt(i - 1), exclusionAt(i)));
        }
        if (!good) in.fail();
        return in.ok();
    }

    gravity_ = gravity;
    gravityAsleep_ = gravityAsleep;
    stepCount_ = steps;
    kinematicDestroyed_ = kinematicDestroyed;
    broadPhaseActive_.resize(slots);
    active.copyTo(broadPhaseActive_.data());
    kinematicRoom_.resize(slots);
    kinematicRoomKnown_ = false;
    prevContactPairKeys_.clear();
    for (size_t i = 0; i < keyCount; ++i) {
        prevContactPairKeys_.push_back(keyAt(i));
    }
    restoredTouches_.resize(touches.count);
    touches.copyTo(restoredTouches_.data());
    manifolds_.clear();
    collisionExclusions_.clear();
    for (size_t i = 0; i < exclusionCount; ++i) {
        collisionExclusions_.push_back(exclusionAt(i));
    }

    {
        // The scene queries are told of the bodies that changed. Their trees answer the same whatever their shape.
        const auto lock = queries_.lockForWrite();
        for (const BodyId id : stateChanges_.gone) {
            queries_.removeBody(id);
        }
        size_t leaving = 0;
        for (uint32_t i = 0; i < slots; ++i) {
            uint8_t& change = stateChanges_.slots[i];
            if (bodies_.alive[i] == 0) {
                change = 0;
                continue;
            }
            const Shape* const shape = bodies_.complexShapes[i] ? bodies_.complexShapes[i].get() : bodies_.shapes[i].get();
            if (shape != nullptr && shape->type() == ShapeType::TriangleMesh) {
                change = BodyStorage::StateChanges::kOther; // it may have been deformed in place
            }
            if (change != BodyStorage::StateChanges::kMoved) continue;
            switch (queries_.stageBodyTransform(bodies_.idAt(i), {bodies_.positionAt(i), bodies_.rotationAt(i)})) {
            case SceneQueries::StagedTransform::Done: change = 0; break;
            case SceneQueries::StagedTransform::NeedsTreeUpdate: ++leaving; break;
            case SceneQueries::StagedTransform::UnknownBody: change = BodyStorage::StateChanges::kOther; break;
            }
        }
        const bool rebuild = leaving != 0 && queries_.dynamicRebuildDue(leaving);
        for (uint32_t i = 0; i < slots; ++i) {
            const uint8_t change = stateChanges_.slots[i];
            if (change != 0) syncBodyToQueries(i, change == BodyStorage::StateChanges::kMoved, rebuild);
        }
        if (rebuild) {
            queries_.rebuildDynamicTree();
        }
    }

    snapshotChanged_.clear();
    bodies_.publishSnapshot(stepCount_);
    snapshotEverything_ = true;
    previousStepSparse_ = false;
    return true;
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
