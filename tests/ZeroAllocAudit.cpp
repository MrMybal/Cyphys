#include "cyphys/Cyphys.h"

#include <atomic>
#include <cstdlib>
#include <iostream>
#include <new>

namespace {

std::atomic<bool> gTrackAllocs{false};
std::atomic<size_t> gAllocCount{0};
std::atomic<size_t> gAllocBytes{0};

} // namespace

void* operator new(std::size_t size) {
    if (gTrackAllocs.load(std::memory_order_relaxed)) {
        gAllocCount.fetch_add(1, std::memory_order_relaxed);
        gAllocBytes.fetch_add(size, std::memory_order_relaxed);
    }
    if (void* p = std::malloc(size > 0 ? size : 1)) {
        return p;
    }
    throw std::bad_alloc();
}

void* operator new(std::size_t size, std::align_val_t align) {
    if (gTrackAllocs.load(std::memory_order_relaxed)) {
        gAllocCount.fetch_add(1, std::memory_order_relaxed);
        gAllocBytes.fetch_add(size, std::memory_order_relaxed);
    }
    const size_t a = static_cast<size_t>(align);
    const size_t s = size > 0 ? size : a;
#if defined(_MSC_VER)
    if (void* p = _aligned_malloc(s, a)) {
        return p;
    }
#else
    if (void* p = std::aligned_alloc(a, ((s + a - 1) / a) * a)) {
        return p;
    }
#endif
    throw std::bad_alloc();
}

void operator delete(void* ptr) noexcept {
    std::free(ptr);
}

void operator delete(void* ptr, std::size_t) noexcept {
    std::free(ptr);
}

void operator delete(void* ptr, std::align_val_t) noexcept {
#if defined(_MSC_VER)
    _aligned_free(ptr);
#else
    std::free(ptr);
#endif
}

void operator delete(void* ptr, std::size_t, std::align_val_t align) noexcept {
    operator delete(ptr, align);
}

int main() {
    cyphys::SerialJobSystem serial;
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = &serial;
    cfg.solver.substeps = 3;
    cfg.solver.velocityIterations = 6;
    cfg.initialBodyCapacity = 64;
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{30.0f, 1.0f, 30.0f});
    floorDesc.transform.position = {0.0, -1.0, 0.0};
    (void)world.createBody(floorDesc);

    auto boxShape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.5f, 0.5f, 0.5f});
    auto sphereShape = std::make_shared<cyphys::SphereShape>(0.4f);

    for (int i = 0; i < 12; ++i) {
        cyphys::BodyDesc bd;
        bd.motionType = cyphys::MotionType::Dynamic;
        bd.shape = (i % 2 == 0) ? std::static_pointer_cast<const cyphys::Shape>(boxShape)
                                : std::static_pointer_cast<const cyphys::Shape>(sphereShape);
        bd.transform.position = {static_cast<double>(i % 4) * 1.5 - 2.0, 0.5 + static_cast<double>(i / 4) * 1.05, 0.0};
        bd.allowSleep = false; // keep active so solver runs every single frame!
        (void)world.createBody(bd);
    }

    // Warm-up 20 frames to reach steady-state (preallocated pools & warm-start map settled)
    for (int f = 0; f < 20; ++f) {
        world.step(1.0f / 60.0f);
    }

    // Measure allocations across 100 active steady-state simulation frames!
    gAllocCount.store(0, std::memory_order_relaxed);
    gAllocBytes.store(0, std::memory_order_relaxed);
    gTrackAllocs.store(true, std::memory_order_release);

    for (int f = 0; f < 100; ++f) {
        world.step(1.0f / 60.0f);
    }

    gTrackAllocs.store(false, std::memory_order_release);
    const size_t allocs = gAllocCount.load(std::memory_order_relaxed);
    const size_t bytes = gAllocBytes.load(std::memory_order_relaxed);

    if (allocs == 0) {
        std::cout << "[PASS] ZeroAllocAudit (0 heap allocations across 100 active steady-state frames)\n";
        return 0;
    }

    std::cerr << "[FAIL] ZeroAllocAudit: detected " << allocs << " heap allocations (" << bytes
              << " bytes) during 100 steady-state step() frames!\n";
    return 1;
}
