#include "cyphys/dynamics/BodyStorage.h"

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

    snapshots_[0].reserve(initialCapacity);
    snapshots_[1].reserve(initialCapacity);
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
        localInvInertia.push_back(Mat3::zero());
        worldInvInertia.push_back(Mat3::zero());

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

    setPositionAt(idx, desc.transform.position);
    setRotationAt(idx, desc.transform.rotation);
    setLinearVelocityAt(idx, desc.motionType == MotionType::Static ? Vec3::zero() : desc.linearVelocity);
    setAngularVelocityAt(idx, desc.motionType == MotionType::Static ? Vec3::zero() : desc.angularVelocity);
    forceX[idx] = forceY[idx] = forceZ[idx] = 0.0f;
    torqueX[idx] = torqueY[idx] = torqueZ[idx] = 0.0f;

    motionType[idx] = desc.motionType;
    linearDamping[idx] = math::max(desc.linearDamping, 0.0f);
    angularDamping[idx] = math::max(desc.angularDamping, 0.0f);
    gravityFactor[idx] = desc.gravityFactor;
    sleepTimer[idx] = 0.0f;
    sleeping[idx] = (desc.motionType == MotionType::Static) ? 1 : 0;
    allowSleep[idx] = desc.allowSleep ? 1 : 0;
    ccdEnabled[idx] = desc.enableCcd ? 1 : 0;
    isTrigger[idx] = desc.isTrigger ? 1 : 0;
    alive[idx] = 1;

    filters[idx] = desc.filter;
    materials[idx] = desc.material;
    shapes[idx] = desc.shape;
    complexShapes[idx] = desc.complexShape;
    visibilityShapes[idx] = desc.visibilityShape;
    userData[idx] = desc.userData;

    if (desc.motionType == MotionType::Dynamic) {
        MassProperties mp{};
        if (desc.shape) {
            mp = desc.shape->computeMassProperties(math::max(desc.material.density, 1e-4f));
        }
        float mass = mp.mass;
        Mat3 inertiaMat = mp.inertia.matrix;
        if (desc.massOverride > 0.0f) {
            const float ratio = desc.massOverride / math::max(mp.mass, 1e-6f);
            mass = desc.massOverride;
            inertiaMat = inertiaMat * ratio;
        }
        invMass[idx] = (mass > 1e-6f) ? (1.0f / mass) : 1.0f;
        localInvInertia[idx] = inertiaMat.inverse();
    } else {
        invMass[idx] = 0.0f;
        localInvInertia[idx] = Mat3::zero();
    }

    updateWorldInertia(idx);
    ++activeCount_;
    return BodyId{idx, generations[idx]};
}

bool BodyStorage::destroy(BodyId id) {
    if (!isValid(id)) {
        return false;
    }
    const uint32_t idx = id.index;
    alive[idx] = 0;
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
        worldInvInertia[idx] = Mat3::zero();
        return;
    }
    const Mat3 rot = rotationAt(idx).toMat3();
    worldInvInertia[idx] = InertiaTensor::rotateInvInertia(rot, localInvInertia[idx]);
}

void BodyStorage::publishSnapshot(uint64_t stepIndex) {
    const uint32_t writeIdx = 1u - readBufferIndex_.load(std::memory_order_relaxed);
    auto& buf = snapshots_[writeIdx];
    buf.clear();
    const uint32_t n = slotCount();
    for (uint32_t i = 0; i < n; ++i) {
        if (!alive[i]) continue;
        buf.push_back(BodyTransformSnapshot{
            idAt(i),
            positionAt(i),
            rotationAt(i),
            linearVelocityAt(i),
            sleeping[i] != 0,
        });
    }
    snapshotStep_[writeIdx] = stepIndex;
    readBufferIndex_.store(writeIdx, std::memory_order_release);
}

ReadSnapshotView BodyStorage::readSnapshot() const noexcept {
    const uint32_t idx = readBufferIndex_.load(std::memory_order_acquire);
    const auto& buf = snapshots_[idx];
    return ReadSnapshotView{buf.data(), buf.size(), snapshotStep_[idx]};
}

} // namespace cyphys
