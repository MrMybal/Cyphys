#pragma once

#include "cyphys/core/Types.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

namespace cyphys {

/// Linear bump allocator backed by a single 64-byte aligned buffer.
/// The buffer is allocated on first use (an allocator that is never used costs no memory); after that,
/// allocations never touch the heap.
class FrameAllocator {
public:
    explicit FrameAllocator(size_t capacityBytes = 4 * 1024 * 1024);
    ~FrameAllocator();

    FrameAllocator(const FrameAllocator&) = delete;
    FrameAllocator& operator=(const FrameAllocator&) = delete;
    FrameAllocator(FrameAllocator&& other) noexcept;
    FrameAllocator& operator=(FrameAllocator&& other) noexcept;

    /// Allocates size bytes with power-of-two alignment. Returns nullptr on overflow.
    [[nodiscard]] void* allocate(size_t size, size_t alignment = kCacheLineSize) noexcept;

    template <typename T>
    [[nodiscard]] T* allocateArray(size_t count, size_t alignment = alignof(T) > kCacheLineSize ? alignof(T) : kCacheLineSize) noexcept {
        static_assert(std::is_trivially_destructible_v<T>, "FrameAllocator supports trivially destructible types");
        if (count == 0 || count > static_cast<size_t>(-1) / sizeof(T)) {
            return nullptr; // empty request or size overflow
        }
        void* ptr = allocate(count * sizeof(T), alignment);
        if (!ptr) {
            return nullptr;
        }
        T* typed = static_cast<T*>(ptr);
        for (size_t i = 0; i < count; ++i) {
            ::new (static_cast<void*>(typed + i)) T();
        }
        return typed;
    }

    void reset() noexcept {
        offset_ = 0;
    }

    [[nodiscard]] size_t usedBytes() const noexcept {
        return offset_;
    }

    [[nodiscard]] size_t peakBytes() const noexcept {
        return peak_;
    }

    [[nodiscard]] size_t capacityBytes() const noexcept {
        return capacity_;
    }

    [[nodiscard]] size_t remainingBytes() const noexcept {
        return capacity_ - offset_;
    }

    [[nodiscard]] size_t saveMarker() const noexcept {
        return offset_;
    }

    void restoreMarker(size_t marker) noexcept {
        if (marker <= offset_) {
            offset_ = marker;
        }
    }

private:
    std::byte* buffer_ = nullptr;
    size_t capacity_ = 0;
    size_t offset_ = 0;
    size_t peak_ = 0;
};

/// Pool of per-worker FrameAllocators (no contention across threads).
class ThreadFrameAllocators {
public:
    ThreadFrameAllocators(size_t threadCount, size_t bytesPerThread = 1 * 1024 * 1024);

    /// Allocator owned by workerIndex. An out-of-range index (an IJobSystem breaking its contract) gets a
    /// private thread-local overflow allocator instead of silently sharing slot 0 with another thread.
    [[nodiscard]] FrameAllocator& forWorker(size_t workerIndex) noexcept;
    [[nodiscard]] size_t threadCount() const noexcept {
        return allocators_.size();
    }

    void resetAll() noexcept;

private:
    std::vector<FrameAllocator> allocators_;
    size_t bytesPerThread_ = 0;
};

} // namespace cyphys
