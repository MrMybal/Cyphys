#include "cyphys/core/FrameAllocator.h"

#include <cstdlib>
#include <new>

namespace cyphys {

namespace {

std::byte* allocAligned64(size_t size) {
    if (size == 0) {
        return nullptr;
    }
    const size_t rounded = (size + kCacheLineSize - 1) & ~(kCacheLineSize - 1);
    return static_cast<std::byte*>(::operator new(rounded, std::align_val_t{kCacheLineSize}));
}

void freeAligned64(std::byte* ptr) noexcept {
    if (ptr) {
        ::operator delete(ptr, std::align_val_t{kCacheLineSize});
    }
}

} // namespace

FrameAllocator::FrameAllocator(size_t capacityBytes)
    : capacity_(capacityBytes) {}

FrameAllocator::~FrameAllocator() {
    freeAligned64(buffer_);
}

FrameAllocator::FrameAllocator(FrameAllocator&& other) noexcept
    : buffer_(other.buffer_),
      capacity_(other.capacity_),
      offset_(other.offset_),
      peak_(other.peak_) {
    other.buffer_ = nullptr;
    other.capacity_ = 0;
    other.offset_ = 0;
    other.peak_ = 0;
}

FrameAllocator& FrameAllocator::operator=(FrameAllocator&& other) noexcept {
    if (this != &other) {
        freeAligned64(buffer_);
        buffer_ = other.buffer_;
        capacity_ = other.capacity_;
        offset_ = other.offset_;
        peak_ = other.peak_;
        other.buffer_ = nullptr;
        other.capacity_ = 0;
        other.offset_ = 0;
        other.peak_ = 0;
    }
    return *this;
}

void* FrameAllocator::allocate(size_t size, size_t alignment) noexcept {
    if (size == 0 || capacity_ == 0) {
        return nullptr;
    }
    if (!buffer_) {
        try {
            buffer_ = allocAligned64(capacity_);
        } catch (...) {
            return nullptr;
        }
    }
    if (alignment == 0 || (alignment & (alignment - 1)) != 0) {
        alignment = kCacheLineSize;
    }
    const uintptr_t baseAddr = reinterpret_cast<uintptr_t>(buffer_);
    const uintptr_t curAddr = baseAddr + offset_;
    const uintptr_t alignedAddr = (curAddr + (alignment - 1)) & ~(alignment - 1);
    const size_t alignedOffset = static_cast<size_t>(alignedAddr - baseAddr);
    // Overflow-safe capacity check (alignedOffset + size could wrap).
    if (alignedAddr < curAddr || alignedOffset > capacity_ || size > capacity_ - alignedOffset) {
        return nullptr;
    }
    const size_t newOffset = alignedOffset + size;
    offset_ = newOffset;
    if (offset_ > peak_) {
        peak_ = offset_;
    }
    return reinterpret_cast<void*>(alignedAddr);
}

ThreadFrameAllocators::ThreadFrameAllocators(size_t threadCount, size_t bytesPerThread)
    : bytesPerThread_(bytesPerThread) {
    const size_t n = threadCount > 0 ? threadCount : 1;
    allocators_.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        allocators_.emplace_back(bytesPerThread);
    }
}

FrameAllocator& ThreadFrameAllocators::forWorker(size_t workerIndex) noexcept {
    if (workerIndex >= allocators_.size()) {
        thread_local FrameAllocator overflow(0);
        if (overflow.capacityBytes() == 0) {
            overflow = FrameAllocator(bytesPerThread_);
        }
        return overflow;
    }
    return allocators_[workerIndex];
}

void ThreadFrameAllocators::resetAll() noexcept {
    for (auto& alloc : allocators_) {
        alloc.reset();
    }
}

} // namespace cyphys
