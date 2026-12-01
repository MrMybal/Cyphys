#include "cyphys/Cyphys.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/cook/ConvexCooker.h"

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

namespace {

size_t measureSteps(cyphys::PhysicsWorld& world, int warmup, int frames, size_t& bytesOut) {
    for (int f = 0; f < warmup; ++f) {
        world.step(1.0f / 60.0f);
    }
    gAllocCount.store(0, std::memory_order_relaxed);
    gAllocBytes.store(0, std::memory_order_relaxed);
    gTrackAllocs.store(true, std::memory_order_release);
    for (int f = 0; f < frames; ++f) {
        world.step(1.0f / 60.0f);
    }
    gTrackAllocs.store(false, std::memory_order_release);
    bytesOut = gAllocBytes.load(std::memory_order_relaxed);
    return gAllocCount.load(std::memory_order_relaxed);
}

/// Scene 1: primitives on a box floor, serial job system.
size_t runPrimitiveScene(size_t& bytes) {
    cyphys::SerialJobSystem serial;
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = &serial;
    cfg.solver.substeps = 3;
    cfg.solver.velocityIterations = 6;
    cfg.initialBodyCapacity = 64;
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{3000.0f, 3000.0f, 100.0f});
    floorDesc.transform.translation = {0.0, 0.0, -100.0};
    (void)world.createBody(floorDesc);

    auto boxShape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    auto sphereShape = std::make_shared<cyphys::SphereShape>(40.0f);
    for (int i = 0; i < 12; ++i) {
        cyphys::BodyDesc bd;
        bd.motionType = cyphys::MotionType::Dynamic;
        bd.shape = (i % 2 == 0) ? std::static_pointer_cast<const cyphys::Shape>(boxShape)
                                : std::static_pointer_cast<const cyphys::Shape>(sphereShape);
        bd.transform.translation = {0.0, static_cast<double>(i % 4) * 150.0 - 200.0, 50.0 + static_cast<double>(i / 4) * 105.0};
        bd.allowSleep = false; // keep active so solver runs every single frame!
        (void)world.createBody(bd);
    }
    return measureSteps(world, 20, 100, bytes);
}

/// Scene 2: thread pool + triangle mesh floor + convex hulls + compounds (GJK/EPA, mesh and compound paths).
size_t runComplexScene(size_t& bytes) {
    cyphys::WorkStealingJobSystem pool(4);
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = &pool;
    cfg.initialBodyCapacity = 128;
    cyphys::PhysicsWorld world(cfg);

    cyphys::cook::MeshInput floorInput;
    constexpr int kN = 12;
    for (int x = 0; x <= kN; ++x) {
        for (int y = 0; y <= kN; ++y) {
            floorInput.vertices.push_back({static_cast<float>(x - 6) * 100.0f, static_cast<float>(y - 6) * 100.0f, 0.0f});
        }
    }
    for (int x = 0; x < kN; ++x) {
        for (int y = 0; y < kN; ++y) {
            const uint32_t i00 = static_cast<uint32_t>(x * (kN + 1) + y);
            const uint32_t i01 = i00 + 1;        // y + 1
            const uint32_t i10 = i00 + (kN + 1); // x + 1
            const uint32_t i11 = i10 + 1;
            floorInput.indices.insert(floorInput.indices.end(), {i00, i10, i01, i01, i10, i11});
        }
    }
    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = cyphys::cook::cookTriangleMesh(floorInput).value;
    (void)world.createBody(floorDesc);

    std::vector<cyskalyr::Vec3> hullPts;
    for (int i = 0; i < 12; ++i) {
        const float a = 0.5236f * static_cast<float>(i);
        hullPts.push_back({35.0f * cyskalyr::sin(a), 35.0f * cyskalyr::cos(a), (i % 2) ? 30.0f : -30.0f});
    }
    auto hull = cyphys::cook::cookConvexHull(hullPts).value;

    std::vector<cyphys::SubShape> parts(2);
    parts[0].shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{30.0f, 30.0f, 10.0f});
    parts[1].shape = std::make_shared<cyphys::SphereShape>(20.0f);
    parts[1].localTransform.translation = {0.0f, 0.0f, 30.0f};
    auto compound = std::make_shared<cyphys::CompoundShape>(std::move(parts));
    auto box = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{30.0f, 30.0f, 30.0f});

    for (int i = 0; i < 27; ++i) {
        cyphys::BodyDesc bd;
        bd.allowSleep = false;
        if (i % 3 == 0) bd.shape = hull;
        else if (i % 3 == 1) bd.shape = compound;
        else bd.shape = box;
        bd.transform.translation = {50.0 * static_cast<double>(i % 2), static_cast<double>(i % 9 - 4) * 100.0, 60.0 + static_cast<double>(i / 9) * 80.0};
        bd.transform.rotation = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitZ(), 0.1f * static_cast<float>(i))
                              * cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitY(), 0.2f * static_cast<float>(i));
        (void)world.createBody(bd);
    }
    return measureSteps(world, 240, 100, bytes); // long warm-up: the pile must settle so buffers reach their high-water mark
}

} // namespace

int main() {
    size_t bytes1 = 0;
    const size_t allocs1 = runPrimitiveScene(bytes1);
    size_t bytes2 = 0;
    const size_t allocs2 = runComplexScene(bytes2);

    if (allocs1 == 0 && allocs2 == 0) {
        std::cout << "[PASS] ZeroAllocAudit (0 heap allocations across 100 steady-state frames: primitives/serial "
                     "and mesh+hull+compound/4 threads)\n";
        return 0;
    }
    std::cerr << "[FAIL] ZeroAllocAudit: primitives/serial " << allocs1 << " allocs (" << bytes1
              << " B), mesh+hull+compound/4 threads " << allocs2 << " allocs (" << bytes2 << " B) over 100 frames\n";
    return 1;
}
