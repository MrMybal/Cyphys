#include "cyphys/dynamics/BodyStorage.h"
#include "cyphys/collision/Shape.h"
#include "core/SlotScan.h"

#include <cmath>

namespace cyphys {

BodyStorage::BodyStorage(size_t initialCapacity) {
    posX.reserve(initialCapacity);
    posY.reserve(initialCapacity);
    posZ.reserve(initialCapacity);
    rotX.reserve(initialCapacity);
    rotY.reserve(initialCapacity);
    rotZ.reserve(initialCapacity);
    rotW.reserve(initialCapacity);
    velX.reserve(initialCapacity);
    velY.reserve(initialCapacity);
    velZ.reserve(initialCapacity);
    angVelX.reserve(initialCapacity);
    angVelY.reserve(initialCapacity);
    angVelZ.reserve(initialCapacity);
    forceX.reserve(initialCapacity);
    forceY.reserve(initialCapacity);
    forceZ.reserve(initialCapacity);
    torqueX.reserve(initialCapacity);
    torqueY.reserve(initialCapacity);
    torqueZ.reserve(initialCapacity);
    invMass.reserve(initialCapacity);
    linearDamping.reserve(initialCapacity);
    angularDamping.reserve(initialCapacity);
    gravityFactor.reserve(initialCapacity);
    sleepTimer.reserve(initialCapacity);
    localInvInertia.reserve(initialCapacity);
    worldInvInertia.reserve(initialCapacity);
    localCom.reserve(initialCapacity);

    motionType.reserve(initialCapacity);
    sleeping.reserve(initialCapacity);
    allowSleep.reserve(initialCapacity);
    ccdEnabled.reserve(initialCapacity);
    isTrigger.reserve(initialCapacity);
    alive.reserve(initialCapacity);
    generations.reserve(initialCapacity);
    filters.reserve(initialCapacity);
    materials.reserve(initialCapacity);
    shapes.reserve(initialCapacity);
    complexShapes.reserve(initialCapacity);
    visibilityShapes.reserve(initialCapacity);
    userData.reserve(initialCapacity);

    for (auto& snap : snapshots_) {
        snap.reserve(initialCapacity);
    }
}

BodyId BodyStorage::allocate(const BodyDesc& desc) {
    uint32_t idx = kInvalidIndex;
    if (!freeSlots_.empty()) {
        idx = freeSlots_.back();
        freeSlots_.pop_back();
        generations[idx] += 1;
        if (generations[idx] == 0) generations[idx] = 1;
    } else {
        idx = static_cast<uint32_t>(alive.size());
        posX.push_back(0.0); posY.push_back(0.0); posZ.push_back(0.0);
        rotX.push_back(0.0f); rotY.push_back(0.0f); rotZ.push_back(0.0f); rotW.push_back(1.0f);
        velX.push_back(0.0f); velY.push_back(0.0f); velZ.push_back(0.0f);
        angVelX.push_back(0.0f); angVelY.push_back(0.0f); angVelZ.push_back(0.0f);
        forceX.push_back(0.0f); forceY.push_back(0.0f); forceZ.push_back(0.0f);
        torqueX.push_back(0.0f); torqueY.push_back(0.0f); torqueZ.push_back(0.0f);
        invMass.push_back(0.0f);
        linearDamping.push_back(0.0f);
        angularDamping.push_back(0.0f);
        gravityFactor.push_back(1.0f);
        sleepTimer.push_back(0.0f);
        localInvInertia.push_back(cyskalyr::Mat3::zero());
        worldInvInertia.push_back(cyskalyr::Mat3::zero());
        localCom.push_back(cyskalyr::Vec3::zero());

        motionType.push_back(MotionType::Dynamic);
        sleeping.push_back(0);
        allowSleep.push_back(1);
        ccdEnabled.push_back(0);
        isTrigger.push_back(0);
        alive.push_back(0);
        generations.push_back(1);
        filters.push_back({});
        materials.push_back({});
        shapes.push_back(nullptr);
        complexShapes.push_back(nullptr);
        visibilityShapes.push_back(nullptr);
        userData.push_back(0);
    }

    setPositionAt(idx, desc.transform.translation);
    setRotationAt(idx, desc.transform.rotation);
    setLinearVelocityAt(idx, desc.motionType == MotionType::Static ? cyskalyr::Vec3::zero() : desc.linearVelocity);
    setAngularVelocityAt(idx, desc.motionType == MotionType::Static ? cyskalyr::Vec3::zero() : desc.angularVelocity);
    forceX[idx] = forceY[idx] = forceZ[idx] = 0.0f;
    torqueX[idx] = torqueY[idx] = torqueZ[idx] = 0.0f;

    motionType[idx] = desc.motionType;
    linearDamping[idx] = (cyskalyr::max)(desc.linearDamping, 0.0f);
    angularDamping[idx] = (cyskalyr::max)(desc.angularDamping, 0.0f);
    gravityFactor[idx] = desc.gravityFactor;
    sleepTimer[idx] = 0.0f;
    sleeping[idx] = (desc.motionType == MotionType::Static) ? 1 : 0;
    allowSleep[idx] = desc.allowSleep ? 1 : 0;
    ccdEnabled[idx] = desc.enableCcd ? 1 : 0;
    isTrigger[idx] = desc.isTrigger ? 1 : 0;
    alive[idx] = 1;
    ++layoutVersion_;

    filters[idx] = desc.filter;
    materials[idx] = desc.material;
    shapes[idx] = desc.shape;
    complexShapes[idx] = desc.complexShape;
    visibilityShapes[idx] = desc.visibilityShape;
    userData[idx] = desc.userData;

    computeMassProperties(idx, desc.massOverride);

    updateWorldInertia(idx);
    ++activeCount_;
    return BodyId{idx, generations[idx]};
}

void BodyStorage::computeMassProperties(uint32_t idx, float massOverride) noexcept {
    localCom[idx] = cyskalyr::Vec3::zero();
    if (motionType[idx] != MotionType::Dynamic) {
        invMass[idx] = 0.0f;
        localInvInertia[idx] = cyskalyr::Mat3::zero();
        return;
    }
    MassProperties mp{};
    const Shape* shape = shapes[idx] ? shapes[idx].get() : complexShapes[idx].get();
    if (shape) {
        mp = shape->computeMassProperties((cyskalyr::max)(materials[idx].density, 1e-10f)); // kg/cm^3 (1e-4 kg/m^3)
    }
    float mass = mp.mass;
    cyskalyr::Mat3 inertiaMat = mp.inertia.matrix;
    const bool shapeMassValid = cyskalyr::isFinite(mp.mass) && mp.mass > 0.0f;
    if (massOverride > 0.0f) {
        if (shapeMassValid) {
            inertiaMat = inertiaMat * (massOverride / mp.mass);
        } else {
            // No usable shape mass: inertia of a 1 m (100 cm) radius sphere scaled by the override mass, kg.cm^2.
            inertiaMat = cyskalyr::Mat3::fromScale(cyskalyr::Vec3{4000.0f * massOverride, 4000.0f * massOverride, 4000.0f * massOverride});
        }
        mass = massOverride;
    } else if (!shapeMassValid) {
        mass = 1.0f;
        inertiaMat = cyskalyr::Mat3::fromScale(cyskalyr::Vec3{4000.0f, 4000.0f, 4000.0f}); // kg.cm^2
    }
    invMass[idx] = 1.0f / mass;
    localInvInertia[idx] = InertiaTensor::invert(inertiaMat);
    if (cyskalyr::isFinite(mp.centerOfMass.x) && cyskalyr::isFinite(mp.centerOfMass.y) && cyskalyr::isFinite(mp.centerOfMass.z)) {
        localCom[idx] = mp.centerOfMass;
    }
}

bool BodyStorage::destroy(BodyId id) {
    if (!isValid(id)) {
        return false;
    }
    const uint32_t idx = id.index;
    alive[idx] = 0;
    ++layoutVersion_;
    shapes[idx].reset();
    complexShapes[idx].reset();
    visibilityShapes[idx].reset();
    freeSlots_.push_back(idx);
    if (activeCount_ > 0) --activeCount_;
    return true;
}

bool BodyStorage::isValid(BodyId id) const noexcept {
    if (!id.valid() || id.index >= alive.size()) {
        return false;
    }
    return alive[id.index] != 0 && generations[id.index] == id.generation;
}

void BodyStorage::updateWorldInertia(uint32_t idx) noexcept {
    if (motionType[idx] != MotionType::Dynamic) {
        worldInvInertia[idx] = cyskalyr::Mat3::zero();
        return;
    }
    const cyskalyr::Mat3 rot = cyskalyr::Mat3::fromQuat(rotationAt(idx));
    worldInvInertia[idx] = InertiaTensor::rotateInvInertia(rot, localInvInertia[idx]);
}

void BodyStorage::collectMoving(std::vector<uint32_t>& out) const {
    out.clear();
    const uint8_t* const live = alive.data();
    const MotionType* const type = motionType.data();
    const uint8_t* const asleep = sleeping.data();
    collectSlots(slotCount(), out, [live, type, asleep](uint32_t i) noexcept {
        const uint8_t kinematic = static_cast<uint8_t>(type[i] == MotionType::Kinematic);
        const uint8_t dynamicAwake = static_cast<uint8_t>(static_cast<uint8_t>(type[i] == MotionType::Dynamic)
                                                           & static_cast<uint8_t>(asleep[i] == 0));
        return static_cast<uint8_t>(static_cast<uint8_t>(live[i] != 0) & (kinematic | dynamicAwake));
    });
}

void BodyStorage::publishSnapshot(uint64_t stepIndex) {
    writeSnapshot(stepIndex, nullptr, 0, true);
}

void BodyStorage::publishSnapshot(uint64_t stepIndex, std::span<const uint32_t> changed) {
    writeSnapshot(stepIndex, changed.data(), changed.size(), false);
}

void BodyStorage::writeSnapshot(uint64_t stepIndex, const uint32_t* changed, size_t changedCount, bool everything) {
    // The slots changed at this publication are kept for the buffers written later.
    const uint64_t publication = ++snapshotPublications_;
    const size_t entry = static_cast<size_t>(publication % kSnapshotHistory);
    snapshotChangedAll_[entry] = everything || changedCount * kSnapshotRewriteRatio > activeCount_;
    snapshotChanged_[entry].clear();
    if (!snapshotChangedAll_[entry]) {
        snapshotChanged_[entry].insert(snapshotChanged_[entry].end(), changed, changed + changedCount);
    }

    const uint32_t writeIdx = writerSnapshot_;
    auto& buf = snapshots_[writeIdx];
    const auto entryOf = [this](uint32_t i) {
        return BodyTransformSnapshot{idAt(i), positionAt(i), rotationAt(i), linearVelocityAt(i), sleeping[i] != 0};
    };
    // The buffer holds the state of the publication it was last written at. It catches up with the slots changed
    // since, unless it was never written, bodies were created or destroyed, its last write is older than the
    // lists kept, or there is so much to update that writing everything in order is faster.
    const uint64_t written = snapshotWritten_[writeIdx];
    bool rewrite = written == 0 || snapshotLayout_[writeIdx] != layoutVersion_ || publication - written > kSnapshotHistory;
    size_t pending = 0;
    for (uint64_t p = written + 1; !rewrite && p <= publication; ++p) {
        rewrite = snapshotChangedAll_[p % kSnapshotHistory];
        pending += snapshotChanged_[p % kSnapshotHistory].size();
    }
    rewrite = rewrite || pending * kSnapshotRewriteRatio > buf.size();

    const uint32_t n = slotCount();
    if (rewrite) {
        const bool place = snapshotPlaceLayout_ != layoutVersion_;
        if (place) {
            snapshotPlace_.resize(n);
            snapshotPlaceLayout_ = layoutVersion_;
        }
        buf.clear();
        for (uint32_t i = 0; i < n; ++i) {
            if (!alive[i]) continue;
            if (place) snapshotPlace_[i] = static_cast<uint32_t>(buf.size());
            buf.push_back(entryOf(i));
        }
    } else {
        for (uint64_t p = written + 1; p <= publication; ++p) {
            for (const uint32_t i : snapshotChanged_[p % kSnapshotHistory]) {
                if (i < n && alive[i]) buf[snapshotPlace_[i]] = entryOf(i);
            }
        }
    }
    snapshotWritten_[writeIdx] = publication;
    snapshotLayout_[writeIdx] = layoutVersion_;
    snapshotStep_[writeIdx] = stepIndex;
    // Hand the freshly written buffer to the shared slot and take back whatever was there.
    // The consumer-owned buffer is never part of this exchange, so it is never overwritten.
    const uint32_t prev = middleSnapshot_.exchange(writeIdx | kSnapshotFreshBit, std::memory_order_acq_rel);
    writerSnapshot_ = prev & kSnapshotIndexMask;
}

ReadSnapshotView BodyStorage::readSnapshot() const noexcept {
    if ((middleSnapshot_.load(std::memory_order_acquire) & kSnapshotFreshBit) != 0) {
        const uint32_t prev = middleSnapshot_.exchange(readerSnapshot_, std::memory_order_acq_rel);
        readerSnapshot_ = prev & kSnapshotIndexMask;
    }
    const uint32_t idx = readerSnapshot_;
    const auto& buf = snapshots_[idx];
    return ReadSnapshotView{buf.data(), buf.size(), snapshotStep_[idx]};
}

} // namespace cyphys
