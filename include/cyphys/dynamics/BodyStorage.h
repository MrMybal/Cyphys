#pragma once

#include "cyphys/core/Types.h"
#include "cyphys/dynamics/Body.h"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace cyphys {

/// Cache-line aligned contiguous buffer (64-byte aligned for AVX-512 & cache efficiency).
template <typename T>
class AlignedBuffer {
public:
    AlignedBuffer() noexcept = default;
    ~AlignedBuffer() { release(); }

    AlignedBuffer(const AlignedBuffer&) = delete;
    AlignedBuffer& operator=(const AlignedBuffer&) = delete;

    AlignedBuffer(AlignedBuffer&& other) noexcept
        : data_(other.data_), size_(other.size_), capacity_(other.capacity_) {
        other.data_ = nullptr;
        other.size_ = 0;
        other.capacity_ = 0;
    }

    AlignedBuffer& operator=(AlignedBuffer&& other) noexcept {
        if (this != &other) {
            release();
            data_ = other.data_;
            size_ = other.size_;
            capacity_ = other.capacity_;
            other.data_ = nullptr;
            other.size_ = 0;
            other.capacity_ = 0;
        }
        return *this;
    }

    void reserve(size_t newCap) {
        if (newCap <= capacity_) return;
        size_t allocCap = capacity_ == 0 ? 64 : capacity_;
        while (allocCap < newCap) allocCap *= 2;
        T* next = static_cast<T*>(::operator new(allocCap * sizeof(T), std::align_val_t{kCacheLineSize}));
        for (size_t i = 0; i < size_; ++i) {
            ::new (static_cast<void*>(next + i)) T(std::move(data_[i]));
            data_[i].~T();
        }
        if (data_) {
            ::operator delete(data_, std::align_val_t{kCacheLineSize});
        }
        data_ = next;
        capacity_ = allocCap;
    }

    void resize(size_t newSize, const T& val = T{}) {
        if (newSize > capacity_) reserve(newSize);
        for (size_t i = size_; i < newSize; ++i) {
            ::new (static_cast<void*>(data_ + i)) T(val);
        }
        for (size_t i = newSize; i < size_; ++i) {
            data_[i].~T();
        }
        size_ = newSize;
    }

    void push_back(const T& val) {
        if (size_ == capacity_) reserve(capacity_ == 0 ? 64 : capacity_ * 2);
        ::new (static_cast<void*>(data_ + size_)) T(val);
        ++size_;
    }

    [[nodiscard]] T* data() noexcept { return data_; }
    [[nodiscard]] const T* data() const noexcept { return data_; }
    [[nodiscard]] size_t size() const noexcept { return size_; }
    [[nodiscard]] T& operator[](size_t i) noexcept { return data_[i]; }
    [[nodiscard]] const T& operator[](size_t i) const noexcept { return data_[i]; }

private:
    void release() noexcept {
        if (data_) {
            for (size_t i = 0; i < size_; ++i) {
                data_[i].~T();
            }
            ::operator delete(data_, std::align_val_t{kCacheLineSize});
            data_ = nullptr;
            size_ = 0;
            capacity_ = 0;
        }
    }

    T* data_ = nullptr;
    size_t size_ = 0;
    size_t capacity_ = 0;
};

/// Render-ready snapshot of a body transform published lock-free at end of step() for Cyveyl.
struct BodyTransformSnapshot {
    BodyId id = BodyId::invalid();
    WorldPos position = WorldPos::zero();
    Quat rotation = Quat::identity();
    Vec3 linearVelocity = Vec3::zero();
    bool sleeping = false;
};

struct ReadSnapshotView {
    const BodyTransformSnapshot* data = nullptr;
    size_t count = 0;
    uint64_t stepIndex = 0;
};

/// 64-byte aligned Structure-of-Arrays rigid body storage with lock-free double-buffered snapshot.
class BodyStorage {
public:
    explicit BodyStorage(size_t initialCapacity = 256);

    [[nodiscard]] BodyId allocate(const BodyDesc& desc);
    bool destroy(BodyId id);

    [[nodiscard]] bool isValid(BodyId id) const noexcept;
    [[nodiscard]] uint32_t slotCount() const noexcept { return static_cast<uint32_t>(alive.size()); }
    [[nodiscard]] size_t activeCount() const noexcept { return activeCount_; }

    [[nodiscard]] BodyId idAt(uint32_t idx) const noexcept {
        return BodyId{idx, generations[idx]};
    }

    [[nodiscard]] WorldPos positionAt(uint32_t idx) const noexcept {
        return {posX[idx], posY[idx], posZ[idx]};
    }

    void setPositionAt(uint32_t idx, const WorldPos& p) noexcept {
        posX[idx] = p.x;
        posY[idx] = p.y;
        posZ[idx] = p.z;
    }

    [[nodiscard]] Quat rotationAt(uint32_t idx) const noexcept {
        return {rotX[idx], rotY[idx], rotZ[idx], rotW[idx]};
    }

    void setRotationAt(uint32_t idx, const Quat& q) noexcept {
        const Quat n = q.normalized();
        rotX[idx] = n.x;
        rotY[idx] = n.y;
        rotZ[idx] = n.z;
        rotW[idx] = n.w;
    }

    [[nodiscard]] Vec3 linearVelocityAt(uint32_t idx) const noexcept {
        return {velX[idx], velY[idx], velZ[idx]};
    }

    void setLinearVelocityAt(uint32_t idx, const Vec3& v) noexcept {
        velX[idx] = v.x;
        velY[idx] = v.y;
        velZ[idx] = v.z;
    }

    [[nodiscard]] Vec3 angularVelocityAt(uint32_t idx) const noexcept {
        return {angVelX[idx], angVelY[idx], angVelZ[idx]};
    }

    void setAngularVelocityAt(uint32_t idx, const Vec3& w) noexcept {
        angVelX[idx] = w.x;
        angVelY[idx] = w.y;
        angVelZ[idx] = w.z;
    }

    void updateWorldInertia(uint32_t idx) noexcept;

    /// Publishes current transforms to the inactive snapshot buffer and atomically swaps for lock-free readers.
    void publishSnapshot(uint64_t stepIndex);

    /// Lock-free read snapshot for Cyveyl rendering thread.
    [[nodiscard]] ReadSnapshotView readSnapshot() const noexcept;

    // Hot SoA arrays (64-byte aligned)
    AlignedBuffer<double> posX;
    AlignedBuffer<double> posY;
    AlignedBuffer<double> posZ;

    AlignedBuffer<float> rotX;
    AlignedBuffer<float> rotY;
    AlignedBuffer<float> rotZ;
    AlignedBuffer<float> rotW;

    AlignedBuffer<float> velX;
    AlignedBuffer<float> velY;
    AlignedBuffer<float> velZ;

    AlignedBuffer<float> angVelX;
    AlignedBuffer<float> angVelY;
    AlignedBuffer<float> angVelZ;

    AlignedBuffer<float> forceX;
    AlignedBuffer<float> forceY;
    AlignedBuffer<float> forceZ;

    AlignedBuffer<float> torqueX;
    AlignedBuffer<float> torqueY;
    AlignedBuffer<float> torqueZ;

    AlignedBuffer<float> invMass;
    AlignedBuffer<float> linearDamping;
    AlignedBuffer<float> angularDamping;
    AlignedBuffer<float> gravityFactor;
    AlignedBuffer<float> sleepTimer;

    AlignedBuffer<Mat3> localInvInertia;
    AlignedBuffer<Mat3> worldInvInertia;

    std::vector<MotionType> motionType;
    std::vector<uint8_t> sleeping;
    std::vector<uint8_t> allowSleep;
    std::vector<uint8_t> ccdEnabled;
    std::vector<uint8_t> isTrigger;
    std::vector<uint8_t> alive;
    std::vector<uint32_t> generations;

    std::vector<CollisionFilter> filters;
    std::vector<PhysicsMaterial> materials;
    std::vector<std::shared_ptr<const Shape>> shapes;
    std::vector<std::shared_ptr<const Shape>> complexShapes;
    std::vector<std::shared_ptr<const Shape>> visibilityShapes;
    std::vector<uint64_t> userData;

private:
    std::vector<uint32_t> freeSlots_;
    size_t activeCount_ = 0;

    // Lock-free double-buffered snapshots
    std::vector<BodyTransformSnapshot> snapshots_[2];
    uint64_t snapshotStep_[2] = {0, 0};
    std::atomic<uint32_t> readBufferIndex_{0};
};

} // namespace cyphys
