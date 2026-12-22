#pragma once

#include "cyphys/core/Types.h"
#include "cyphys/dynamics/Body.h"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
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
    cyskalyr::DVec3 position = cyskalyr::DVec3::zero();
    cyskalyr::Quat rotation = cyskalyr::Quat::identity();
    cyskalyr::Vec3 linearVelocity = cyskalyr::Vec3::zero();
    bool sleeping = false;
};

struct ReadSnapshotView {
    const BodyTransformSnapshot* data = nullptr;
    size_t count = 0;
    uint64_t stepIndex = 0;
};

class StateReader;
class StateWriter;

/// 64-byte aligned Structure-of-Arrays rigid body storage with lock-free double-buffered snapshot.
class BodyStorage {
public:
    explicit BodyStorage(size_t initialCapacity = 256);

    /// The bodies and the free slots, for PhysicsWorld::saveState.
    void saveState(StateWriter& out) const;
    /// What taking a state changed: the bodies that are no longer there, and per slot what is new to who knows the body.
    struct StateChanges {
        static constexpr uint8_t kMoved = 1;
        static constexpr uint8_t kOther = 2; // another body, shape, filter, motion type or trigger flag
        std::vector<uint8_t> slots;
        std::vector<BodyId> gone;
    };
    /// Without `changes`, only checks the bodies of the state; with it, takes them (after a check that went well).
    bool readState(StateReader& in, StateChanges* changes);

    /// Computes inverse mass, local inverse inertia and local center of mass for slot idx from its shape. A mass > 0
    /// becomes the one given to the body; without it, the last one given counts (massOverride).
    void computeMassProperties(uint32_t idx, float newMassOverride = 0.0f) noexcept;

    [[nodiscard]] BodyId allocate(const BodyDesc& desc);
    bool destroy(BodyId id);

    [[nodiscard]] bool isValid(BodyId id) const noexcept;
    [[nodiscard]] uint32_t slotCount() const noexcept { return static_cast<uint32_t>(alive.size()); }
    [[nodiscard]] size_t activeCount() const noexcept { return activeCount_; }

    [[nodiscard]] BodyId idAt(uint32_t idx) const noexcept {
        return BodyId{idx, generations[idx]};
    }

    [[nodiscard]] cyskalyr::DVec3 positionAt(uint32_t idx) const noexcept {
        return {posX[idx], posY[idx], posZ[idx]};
    }

    void setPositionAt(uint32_t idx, const cyskalyr::DVec3& p) noexcept {
        posX[idx] = p.x;
        posY[idx] = p.y;
        posZ[idx] = p.z;
    }

    [[nodiscard]] cyskalyr::Quat rotationAt(uint32_t idx) const noexcept {
        return {rotX[idx], rotY[idx], rotZ[idx], rotW[idx]};
    }

    void setRotationAt(uint32_t idx, const cyskalyr::Quat& q) noexcept {
        const cyskalyr::Quat n = cyskalyr::normalizeOr(q, cyskalyr::Quat::identity(), 1e-6f);
        rotX[idx] = n.x;
        rotY[idx] = n.y;
        rotZ[idx] = n.z;
        rotW[idx] = n.w;
    }

    [[nodiscard]] cyskalyr::Vec3 linearVelocityAt(uint32_t idx) const noexcept {
        return {velX[idx], velY[idx], velZ[idx]};
    }

    void setLinearVelocityAt(uint32_t idx, const cyskalyr::Vec3& v) noexcept {
        velX[idx] = v.x;
        velY[idx] = v.y;
        velZ[idx] = v.z;
    }

    [[nodiscard]] cyskalyr::Vec3 angularVelocityAt(uint32_t idx) const noexcept {
        return {angVelX[idx], angVelY[idx], angVelZ[idx]};
    }

    void setAngularVelocityAt(uint32_t idx, const cyskalyr::Vec3& w) noexcept {
        angVelX[idx] = w.x;
        angVelY[idx] = w.y;
        angVelZ[idx] = w.z;
    }

    void updateWorldInertia(uint32_t idx) noexcept;

    /// Slots of the bodies that can move, in slot order: the alive kinematic bodies and the alive dynamic bodies
    /// that are awake. One pass over three byte arrays, a small fraction of a nanosecond per sleeping body.
    void collectMoving(std::vector<uint32_t>& out) const;

    /// Publishes current transforms into the writer-owned buffer of a lock-free triple buffer.
    /// The buffer currently held by the consumer is never touched by the writer.
    void publishSnapshot(uint64_t stepIndex);

    /// Same snapshot, written faster when few bodies changed. `changed` must list every slot whose pose, linear
    /// velocity or sleeping flag may differ from the previous publication (any order, repeats allowed); bodies
    /// created or destroyed since then need not be listed. Only the entries of the listed slots are rewritten,
    /// unless they are many or bodies were created or destroyed, in which case the whole buffer is.
    void publishSnapshot(uint64_t stepIndex, std::span<const uint32_t> changed);

    /// Lock-free read snapshot for a single consumer thread (e.g. the Cyveyl render thread).
    /// The returned view stays valid until the same consumer calls readSnapshot() again.
    /// Only one thread at a time may consume snapshots.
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
    /// The mass given to the body (kg), 0 when it comes from its shape and its density. Kept while the body is not
    /// dynamic, and its inverse mass 0.
    AlignedBuffer<float> massOverride;
    AlignedBuffer<float> linearDamping;
    AlignedBuffer<float> angularDamping;
    AlignedBuffer<float> gravityFactor;
    AlignedBuffer<float> sleepTimer;

    AlignedBuffer<cyskalyr::Mat3> localInvInertia;
    AlignedBuffer<cyskalyr::Mat3> worldInvInertia;
    /// Center of mass in the body's local frame. positionAt() is the body origin, linear velocity is
    /// the velocity of the center of mass, and rotations happen about the center of mass.
    std::vector<cyskalyr::Vec3> localCom;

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
    void writeSnapshot(uint64_t stepIndex, const uint32_t* changed, size_t changedCount, bool everything);

    std::vector<uint32_t> freeSlots_;
    size_t activeCount_ = 0;
    uint64_t layoutVersion_ = 0; // bumped by allocate() and destroy(): which slots are alive, and their ids

    // Lock-free triple-buffered snapshots (single producer / single consumer).
    static constexpr uint32_t kSnapshotFreshBit = 4u;
    static constexpr uint32_t kSnapshotIndexMask = 3u;
    std::vector<BodyTransformSnapshot> snapshots_[3];
    uint64_t snapshotStep_[3] = {0, 0, 0};
    uint32_t writerSnapshot_ = 0;                       // producer-owned
    mutable uint32_t readerSnapshot_ = 2;               // consumer-owned
    mutable std::atomic<uint32_t> middleSnapshot_{1};   // shared slot index | fresh bit

    // What a buffer needs to catch up without being rewritten in full: the slots changed at each of the last
    // publications (a buffer was last written one to a few publications ago), and the place of every slot in it.
    static constexpr uint32_t kSnapshotHistory = 4;
    static constexpr size_t kSnapshotRewriteRatio = 4;   // more than one entry in four to update: rewrite in full
    std::vector<uint32_t> snapshotChanged_[kSnapshotHistory];
    bool snapshotChangedAll_[kSnapshotHistory] = {true, true, true, true};
    uint64_t snapshotPublications_ = 0;
    uint64_t snapshotWritten_[3] = {0, 0, 0};            // publication each buffer was last written at (0: never)
    uint64_t snapshotLayout_[3] = {0, 0, 0};             // layoutVersion_ each buffer was last written with
    std::vector<uint32_t> snapshotPlace_;                // slot -> index in the buffers, for snapshotPlaceLayout_
    uint64_t snapshotPlaceLayout_ = ~uint64_t{0};
};

} // namespace cyphys
