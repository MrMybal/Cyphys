// Regression tests for the Core / World fixes from the 2026-11 code audit.
#include "cyphys/Cyphys.h"
#include "cyphys/cook/ConvexCooker.h"

#include <atomic>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <thread>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] AuditCoreRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

using namespace cyphys;

// ---------------------------------------------------------------------------------------------
// 1. Deterministic trigonometry: accurate to float precision and exact on special values.
// ---------------------------------------------------------------------------------------------
void testDeterministicTrig() {
    double maxErr = 0.0;
    for (int i = -20000; i <= 20000; ++i) {
        const float x = static_cast<float>(i) * 0.0031f; // ~[-62, 62]
        const double xd = static_cast<double>(x);
        maxErr = std::fmax(maxErr, std::fabs(static_cast<double>(cyskalyr::sin(x)) - std::sin(xd)));
        maxErr = std::fmax(maxErr, std::fabs(static_cast<double>(cyskalyr::cos(x)) - std::cos(xd)));
        const float y = static_cast<float>((i * 7919) % 2001 - 1000) * 0.01f;
        maxErr = std::fmax(maxErr, std::fabs(static_cast<double>(cyskalyr::atan2(y, x)) - std::atan2(static_cast<double>(y), xd)));
        maxErr = std::fmax(maxErr, std::fabs(static_cast<double>(cyskalyr::atan(x)) - std::atan(xd)));
    }
    for (int i = -1000; i <= 1000; ++i) {
        const float v = static_cast<float>(i) * 0.001f;
        maxErr = std::fmax(maxErr, std::fabs(static_cast<double>(cyskalyr::acos(v)) - std::acos(static_cast<double>(v))));
        maxErr = std::fmax(maxErr, std::fabs(static_cast<double>(cyskalyr::asin(v)) - std::asin(static_cast<double>(v))));
    }
    for (int i = -300; i <= 300; ++i) {
        const float x = static_cast<float>(i) * 0.005f; // tan away from the poles
        maxErr = std::fmax(maxErr, std::fabs(static_cast<double>(cyskalyr::tan(x)) - std::tan(static_cast<double>(x))) / (1.0 + std::fabs(std::tan(static_cast<double>(x)))));
    }
    CHECK(maxErr < 4e-7); // ~ float resolution near 1

    CHECK(cyskalyr::sin(0.0f) == 0.0f);
    CHECK(cyskalyr::cos(0.0f) == 1.0f);
    CHECK(cyskalyr::atan2(0.0f, 1.0f) == 0.0f);
    CHECK(cyskalyr::atan2(0.0f, -1.0f) == cyskalyr::kPi);
    CHECK(cyskalyr::atan2(-0.0f, -1.0f) == -cyskalyr::kPi);
    CHECK(cyskalyr::atan2(1.0f, 0.0f) == cyskalyr::kHalfPi);
    CHECK(cyskalyr::atan2(-1.0f, 0.0f) == -cyskalyr::kHalfPi);
    CHECK(std::isnan(cyskalyr::sin(std::numeric_limits<float>::infinity())));
    CHECK(std::isnan(cyskalyr::atan2(std::numeric_limits<float>::quiet_NaN(), 1.0f)));
    CHECK(std::isfinite(cyskalyr::sin(1.0e30f)));
}

// ---------------------------------------------------------------------------------------------
// 2. cyskalyr::Mat3::inverse uses a scale-relative threshold: tiny inertia tensors invert correctly.
// ---------------------------------------------------------------------------------------------
void testMat3Inverse() {
    // Small diagonal tensor: I = 0.125 * 0.05^2 / 6 ~ 5.2e-5 (det ~ 1.4e-13 < old absolute 1e-12 threshold).
    const float iSmall = 0.125f * 0.05f * 0.05f / 6.0f;
    const cyskalyr::Mat3 inv = InertiaTensor::invert(cyskalyr::Mat3::fromScale({iSmall, iSmall, iSmall}));
    CHECK(std::fabs(inv.c0.x * iSmall - 1.0f) < 1e-5f);
    CHECK(std::fabs(inv.c2.z * iSmall - 1.0f) < 1e-5f);

    // Tiny tensor (det ~ 1e-39 underflows in float; computed in double).
    const float iTiny = 1.0e-13f;
    const cyskalyr::Mat3 invTiny = InertiaTensor::invert(cyskalyr::Mat3::fromScale({iTiny, 2.0f * iTiny, 3.0f * iTiny}));
    CHECK(std::fabs(invTiny.c1.y * 2.0f * iTiny - 1.0f) < 1e-5f);

    const cyskalyr::Mat3 singular{{1.0f, 2.0f, 3.0f}, {2.0f, 4.0f, 6.0f}, {0.0f, 1.0f, 0.0f}};
    const cyskalyr::Mat3 zero = InertiaTensor::invert(singular);
    CHECK(zero.c0.x == 0.0f && zero.c1.y == 0.0f && zero.c2.z == 0.0f);

    const cyskalyr::Mat3 m{{2.0f, 0.5f, -1.0f}, {0.3f, 3.0f, 0.2f}, {-0.7f, 0.1f, 1.5f}};
    const cyskalyr::Mat3 p = m * InertiaTensor::invert(m);
    CHECK(std::fabs(p.c0.x - 1.0f) < 1e-5f && std::fabs(p.c1.y - 1.0f) < 1e-5f && std::fabs(p.c2.z - 1.0f) < 1e-5f);
    CHECK(std::fabs(p.c0.y) < 1e-5f && std::fabs(p.c1.z) < 1e-5f && std::fabs(p.c2.x) < 1e-5f);
}

// ---------------------------------------------------------------------------------------------
// 3. Small bodies can rotate (inverse inertia no longer zeroed) and COM-relative impulses.
// ---------------------------------------------------------------------------------------------
void testSmallBodyRotatesAndCom() {
    SerialJobSystem serial;
    PhysicsWorldConfig cfg;
    cfg.jobSystem = &serial;
    cfg.gravity = cyskalyr::Vec3::zero();
    PhysicsWorld world(cfg);

    BodyDesc d;
    d.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{2.5f, 2.5f, 2.5f}); // 5 cm cube
    d.material.density = 1.0e-3f;                                  // 1000 kg/m^3
    d.angularDamping = 0.0f;
    const BodyId pebble = world.createBody(d);
    CHECK(world.bodies().localInvInertia[pebble.index].c0.x > 0.0f);
    world.applyImpulseAtPoint(pebble, {0.0f, 0.0f, 0.1f}, cyskalyr::DVec3{0.0, 2.5, 0.0});
    CHECK(cyskalyr::lengthSquared(world.getBodyAngularVelocity(pebble)) > 0.0f);

    // Hull whose vertices are offset from the body origin: COM is stored and used as the lever-arm pivot.
    std::vector<cyskalyr::Vec3> pts;
    for (int i = 0; i < 8; ++i) {
        pts.push_back({(i & 4) ? 50.0f : -50.0f, 200.0f + ((i & 1) ? 50.0f : -50.0f), (i & 2) ? 50.0f : -50.0f});
    }
    auto hull = cook::cookConvexHull(pts);
    CHECK(hull.ok());
    if (hull.ok()) {
        BodyDesc hd;
        hd.shape = hull.value;
        hd.angularDamping = 0.0f;
        hd.transform.translation = {0.0, 0.0, 1000.0};
        const BodyId hb = world.createBody(hd);
        const cyskalyr::Vec3 com = world.bodies().localCom[hb.index];
        CHECK(std::fabs(com.x) < 0.1f && std::fabs(com.y - 200.0f) < 0.1f && std::fabs(com.z) < 0.1f);
        // An impulse through the COM must not create spin.
        world.applyImpulseAtPoint(hb, {0.0f, 0.0f, 100.0f}, cyskalyr::DVec3{0.0, 200.0, 1000.0});
        CHECK(cyskalyr::length(world.getBodyAngularVelocity(hb)) < 1e-5f);
    }
}

// ---------------------------------------------------------------------------------------------
// 4. Triple-buffered snapshot: a concurrent reader never observes a torn / overwritten buffer.
// ---------------------------------------------------------------------------------------------
void testSnapshotTripleBuffer() {
    BodyStorage storage(64);
    std::vector<BodyId> ids;
    for (int i = 0; i < 48; ++i) {
        BodyDesc d;
        d.motionType = MotionType::Kinematic;
        ids.push_back(storage.allocate(d));
    }
    // Give the reader an initial snapshot and wait for its first completed read. Without this
    // handshake a busy host can finish all publications before the reader is scheduled at all.
    storage.publishSnapshot(0);
    std::atomic<bool> readerReady{false};
    std::atomic<bool> done{false};
    std::atomic<int> torn{0};
    std::atomic<int> reads{0};
    std::thread reader([&]() {
        while (!done.load(std::memory_order_acquire)) {
            const ReadSnapshotView v = storage.readSnapshot();
            if (v.count == 0) continue;
            const double expected = static_cast<double>(v.stepIndex);
            for (size_t k = 0; k < v.count; ++k) {
                // Re-read slowly to widen any race window.
                if (v.data[k].position.y != expected || v.data[k].position.z != expected) {
                    torn.fetch_add(1, std::memory_order_relaxed);
                    break;
                }
            }
            if (reads.fetch_add(1, std::memory_order_relaxed) == 0) {
                readerReady.store(true, std::memory_order_release);
                readerReady.notify_one();
            }
        }
    });
    readerReady.wait(false, std::memory_order_acquire);
    for (uint64_t step = 1; step <= 20000; ++step) {
        for (BodyId id : ids) {
            storage.setPositionAt(id.index, cyskalyr::DVec3{0.0, static_cast<double>(step), static_cast<double>(step)});
        }
        storage.publishSnapshot(step);
    }
    done.store(true, std::memory_order_release);
    reader.join();
    CHECK(torn.load() == 0);
    CHECK(reads.load() > 0);
    const ReadSnapshotView last = storage.readSnapshot();
    CHECK(last.stepIndex == 20000 && last.count == ids.size());
}

// ---------------------------------------------------------------------------------------------
// 5. step() rejects NaN / inf / negative dt without touching the state.
// ---------------------------------------------------------------------------------------------
void testInvalidDt() {
    SerialJobSystem serial;
    PhysicsWorldConfig cfg;
    cfg.jobSystem = &serial;
    PhysicsWorld world(cfg);
    BodyDesc d;
    d.shape = std::make_shared<SphereShape>(50.0f);
    d.transform.translation = {0.0, 0.0, 500.0};
    const BodyId b = world.createBody(d);
    world.step(1.0f / 60.0f);
    const uint64_t h = world.stateHash64();
    world.step(std::numeric_limits<float>::quiet_NaN());
    world.step(std::numeric_limits<float>::infinity());
    world.step(-0.016f);
    world.step(0.0f);
    CHECK(world.stateHash64() == h);
    CHECK(std::isfinite(world.getBodyTransform(b).translation.z));
}

// ---------------------------------------------------------------------------------------------
// 6. Contact events: one event per pair (compounds aggregated) and Removed carries the body ids.
// ---------------------------------------------------------------------------------------------
struct RecordingListener final : IContactListener {
    int added = 0;
    int persisted = 0;
    int addedThisStep = 0;
    int maxAddedOrPersistedPerStep = 0;
    int stepEvents = 0;
    std::vector<std::pair<BodyId, BodyId>> removed;
    float maxApproach = 0.0f;
    float maxImpulse = 0.0f;
    void onContactAdded(const ContactEvent& e) override {
        ++added;
        ++stepEvents;
        maxApproach = (cyskalyr::max)(maxApproach, e.approachSpeed);
        maxImpulse = (cyskalyr::max)(maxImpulse, e.normalImpulse);
    }
    void onContactPersisted(const ContactEvent& e) override {
        ++persisted;
        ++stepEvents;
        maxImpulse = (cyskalyr::max)(maxImpulse, e.normalImpulse);
    }
    void onContactRemoved(BodyId a, BodyId b) override { removed.emplace_back(a, b); }
    void endStep() {
        maxAddedOrPersistedPerStep = (std::max)(maxAddedOrPersistedPerStep, stepEvents);
        stepEvents = 0;
    }
};

void testContactEvents() {
    SerialJobSystem serial;
    PhysicsWorldConfig cfg;
    cfg.jobSystem = &serial;
    PhysicsWorld world(cfg);
    RecordingListener listener;
    world.setContactListener(&listener);

    BodyDesc floor;
    floor.motionType = MotionType::Static;
    floor.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{1000.0f, 1000.0f, 50.0f});
    floor.transform.translation = {0.0, 0.0, -50.0};
    const BodyId floorId = world.createBody(floor);

    // Compound with two separated feet: two manifolds against the floor, but one pair.
    std::vector<SubShape> children(2);
    children[0].shape = std::make_shared<BoxShape>(cyskalyr::Vec3{20.0f, 20.0f, 20.0f});
    children[0].localTransform.translation = {0.0f, -60.0f, 0.0f};
    children[1].shape = std::make_shared<BoxShape>(cyskalyr::Vec3{20.0f, 20.0f, 20.0f});
    children[1].localTransform.translation = {0.0f, 60.0f, 0.0f};
    BodyDesc table;
    table.shape = std::make_shared<CompoundShape>(std::move(children));
    table.transform.translation = {0.0, 0.0, 60.0};
    table.allowSleep = false;
    const BodyId tableId = world.createBody(table);

    for (int i = 0; i < 90; ++i) {
        world.step(1.0f / 60.0f);
        listener.endStep();
    }
    CHECK(listener.added == 1);
    CHECK(listener.persisted > 10);
    CHECK(listener.maxAddedOrPersistedPerStep == 1); // one event per pair per step
    CHECK(listener.maxApproach > 100.0f);              // pre-solve approach speed (~280 cm/s at impact)
    CHECK(listener.maxImpulse > 0.0f);

    // Lift the table away: Removed must name the pair.
    world.setBodyTransform(tableId, cyskalyr::WorldRigidTransform{{0.0, 0.0, 500.0}, cyskalyr::Quat::identity()});
    world.step(1.0f / 60.0f);
    CHECK(listener.removed.size() == 1);
    if (listener.removed.size() == 1) {
        const auto [a, b] = listener.removed[0];
        CHECK((a == floorId && b == tableId) || (a == tableId && b == floorId));
    }
}

// ---------------------------------------------------------------------------------------------
// 7. Collision exclusions (ref-counted).
// ---------------------------------------------------------------------------------------------
void testCollisionExclusion() {
    SerialJobSystem serial;
    PhysicsWorldConfig cfg;
    cfg.jobSystem = &serial;
    cfg.gravity = cyskalyr::Vec3::zero();
    PhysicsWorld world(cfg);
    BodyDesc d;
    d.shape = std::make_shared<SphereShape>(50.0f);
    d.allowSleep = false;
    d.transform.translation = {0.0, 0.0, 0.0};
    const BodyId a = world.createBody(d);
    d.transform.translation = {0.0, 60.0, 0.0};
    const BodyId b = world.createBody(d);

    world.addCollisionExclusion(a, b);
    world.addCollisionExclusion(b, a); // refcount 2
    CHECK(world.isCollisionExcluded(a, b));
    auto gap = [&]() { return world.getBodyTransform(b).translation.y - world.getBodyTransform(a).translation.y; };
    for (int i = 0; i < 10; ++i) world.step(1.0f / 60.0f);
    CHECK(cyskalyr::lengthSquared(world.getBodyLinearVelocity(a)) == 0.0f);
    CHECK(std::fabs(gap() - 60.0) < 1e-7); // no contact while excluded
    world.removeCollisionExclusion(a, b);
    CHECK(world.isCollisionExcluded(a, b)); // still one reference
    world.removeCollisionExclusion(a, b);
    CHECK(!world.isCollisionExcluded(a, b));
    for (int i = 0; i < 60; ++i) world.step(1.0f / 60.0f);
    CHECK(gap() > 90.0); // soft contact pushes the overlapping spheres apart once collisions are back
}

// ---------------------------------------------------------------------------------------------
// 8. 1 thread == N threads with compounds (several manifolds per pair; no unstable sort anymore).
// ---------------------------------------------------------------------------------------------
uint64_t runCompoundScene(IJobSystem* js) {
    PhysicsWorldConfig cfg;
    cfg.jobSystem = js;
    PhysicsWorld world(cfg);
    BodyDesc floor;
    floor.motionType = MotionType::Static;
    floor.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{3000.0f, 3000.0f, 50.0f});
    floor.transform.translation = {0.0, 0.0, -50.0};
    (void)world.createBody(floor);
    std::vector<SubShape> legs;
    for (int k = 0; k < 4; ++k) {
        SubShape s;
        s.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{5.0f, 5.0f, 30.0f});
        s.localTransform.translation = {(k & 2) ? 40.0f : -40.0f, (k & 1) ? 40.0f : -40.0f, 0.0f};
        legs.push_back(s);
    }
    SubShape top;
    top.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 5.0f});
    top.localTransform.translation = {0.0f, 0.0f, 35.0f};
    legs.push_back(top);
    auto chair = std::make_shared<CompoundShape>(std::move(legs));
    for (int i = 0; i < 24; ++i) {
        BodyDesc c;
        c.shape = chair;
        c.transform.translation = {0.0, static_cast<double>(i % 6) * 130.0 - 300.0, 50.0 + static_cast<double>(i / 6) * 90.0};
        c.transform.rotation = cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitZ(), 0.1f * static_cast<float>(i)) *
                               cyskalyr::Quat::fromAxisAngle(cyskalyr::Vec3::unitY(), 0.05f * static_cast<float>(i));
        (void)world.createBody(c);
    }
    for (int f = 0; f < 240; ++f) world.step(1.0f / 60.0f);
    return world.stateHash64();
}

/// External job system honouring only the documented IJobSystem contract: ranges are NOT aligned on the grain
/// (odd sizes) and run concurrently on separate threads with unique worker indices.
class UnalignedJobSystem final : public IJobSystem {
public:
    [[nodiscard]] size_t workerCount() const noexcept override { return 3; }
    void parallelFor(size_t count, size_t grainSize,
                     const std::function<void(size_t, size_t, size_t)>& fn) override {
        if (count == 0) return;
        const size_t g = grainSize > 0 ? grainSize : 1;
        // Three ranges with deliberately misaligned boundaries.
        const size_t cut1 = (std::min)(count, g + (g > 1 ? g / 2 + 1 : 0));
        const size_t cut2 = (std::min)(count, cut1 + (count - cut1) / 2 + 1);
        std::thread t1([&]() { if (cut1 < cut2) fn(cut1, cut2, 1); });
        std::thread t2([&]() { if (cut2 < count) fn(cut2, count, 2); });
        fn(0, cut1, 0);
        t1.join();
        t2.join();
    }
};

void testCompoundDeterminism() {
    SerialJobSystem serial;
    WorkStealingJobSystem pool4(4);
    WorkStealingJobSystem pool8(8);
    UnalignedJobSystem unaligned;
    const uint64_t h1 = runCompoundScene(&serial);
    const uint64_t h4 = runCompoundScene(&pool4);
    const uint64_t h8 = runCompoundScene(&pool8);
    const uint64_t hu = runCompoundScene(&unaligned);
    CHECK(h1 == h4);
    CHECK(h1 == h8);
    CHECK(h1 == hu); // narrow-phase output is owned per chunk whatever the range layout
}

// ---------------------------------------------------------------------------------------------------------------
// 8b. Trigger bodies: skipped by raycasts / shape casts unless requested, reported by overlaps; locked queryAabb.
// ---------------------------------------------------------------------------------------------------------------
void testTriggerQueries() {
    SerialJobSystem serial;
    PhysicsWorldConfig cfg;
    cfg.jobSystem = &serial;
    PhysicsWorld world(cfg);
    BodyDesc trig;
    trig.motionType = MotionType::Static;
    trig.isTrigger = true;
    trig.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    trig.transform.translation = {0.0, 200.0, 0.0};
    const BodyId trigId = world.createBody(trig);
    BodyDesc wall;
    wall.motionType = MotionType::Static;
    wall.shape = std::make_shared<BoxShape>(cyskalyr::Vec3{100.0f, 10.0f, 100.0f});
    wall.transform.translation = {0.0, 500.0, 0.0};
    const BodyId wallId = world.createBody(wall);

    QueryFilter qf{};
    qf.complexity = QueryComplexity::Any;
    qf.filter = CollisionFilter{};
    RaycastHit rh{};
    CHECK(world.queries().raycast(cyskalyr::DVec3{0.0, 0.0, 0.0}, cyskalyr::Vec3::unitY(), 1000.0f, qf, rh));
    CHECK(rh.bodyId == wallId);
    qf.includeTriggers = true;
    CHECK(world.queries().raycast(cyskalyr::DVec3{0.0, 0.0, 0.0}, cyskalyr::Vec3::unitY(), 1000.0f, qf, rh));
    CHECK(rh.bodyId == trigId);
    qf.includeTriggers = false;

    SphereShape probe(20.0f);
    ShapeCastHit sh{};
    CHECK(world.queries().shapeCast(probe, cyskalyr::WorldRigidTransform{{0.0, 0.0, 0.0}, cyskalyr::Quat::identity()}, cyskalyr::Vec3::unitY(), 1000.0f, qf, sh));
    CHECK(sh.bodyId == wallId);

    // ignoreFn rejects the wall as well -> nothing left to hit.
    qf.ignoreUser = &wallId;
    qf.ignoreFn = [](const void* user, BodyId id) { return id == *static_cast<const BodyId*>(user); };
    CHECK(!world.queries().shapeCast(probe, cyskalyr::WorldRigidTransform{{0.0, 0.0, 0.0}, cyskalyr::Quat::identity()}, cyskalyr::Vec3::unitY(), 1000.0f, qf, sh));
    qf.ignoreFn = nullptr;

    std::vector<OverlapHit> hits;
    world.queries().overlap(probe, cyskalyr::WorldRigidTransform{{0.0, 200.0, 0.0}, cyskalyr::Quat::identity()}, qf, hits);
    CHECK(hits.size() == 1 && hits[0].bodyId == trigId);

    size_t found = 0;
    world.queries().queryAabb(kAllBroadPhaseLayers, cyskalyr::DAabb{{-1000.0, -1000.0, -1000.0}, {1000.0, 1000.0, 1000.0}},
                              [&found](BodyId) { ++found; });
    CHECK(found >= 2);
}

// ---------------------------------------------------------------------------------------------
// 9. Job system: exceptions propagate, nested parallelFor does not deadlock.
// ---------------------------------------------------------------------------------------------
void testJobSystem() {
    WorkStealingJobSystem pool(4);
    bool caught = false;
    try {
        pool.parallelFor(1000, 10, [](size_t begin, size_t, size_t) {
            if (begin == 500) throw std::runtime_error("boom");
        });
    } catch (const std::runtime_error&) {
        caught = true;
    }
    CHECK(caught);

    // Pool still usable afterwards, and nested calls run inline.
    std::atomic<size_t> total{0};
    pool.parallelFor(64, 1, [&](size_t, size_t, size_t) {
        pool.parallelFor(100, 7, [&](size_t b, size_t e, size_t) { total.fetch_add(e - b); });
    });
    CHECK(total.load() == 64u * 100u);

    // Coverage: every index visited exactly once.
    std::vector<std::atomic<int>> hits(5000);
    std::atomic<bool> badWorker{false};
    pool.parallelFor(hits.size(), 13, [&](size_t b, size_t e, size_t w) {
        if (w >= pool.workerCount()) badWorker.store(true);
        for (size_t i = b; i < e; ++i) hits[i].fetch_add(1);
    });
    CHECK(!badWorker.load());
    bool allOnce = true;
    for (auto& h : hits) allOnce = allOnce && h.load() == 1;
    CHECK(allOnce);
}

// ---------------------------------------------------------------------------------------------
// 10. FrameAllocator overflow checks.
// ---------------------------------------------------------------------------------------------
void testFrameAllocator() {
    FrameAllocator fa(4096);
    CHECK(fa.allocate(16) != nullptr);
    CHECK(fa.allocate(static_cast<size_t>(-1) - 8) == nullptr);
    CHECK(fa.allocateArray<uint64_t>(static_cast<size_t>(-1) / 4) == nullptr);
    CHECK(fa.allocate(8192) == nullptr);
    CHECK(fa.allocate(1024) != nullptr);
    FrameAllocator unused(1 << 20);
    CHECK(unused.usedBytes() == 0);

    ThreadFrameAllocators pool(2, 1024);
    FrameAllocator& w0 = pool.forWorker(0);
    FrameAllocator& bad = pool.forWorker(99);
    CHECK(&w0 != &bad); // out-of-range worker never aliases slot 0
    CHECK(bad.allocate(64) != nullptr);
}

} // namespace

int main() {
    testDeterministicTrig();
    testMat3Inverse();
    testSmallBodyRotatesAndCom();
    testSnapshotTripleBuffer();
    testInvalidDt();
    testContactEvents();
    testCollisionExclusion();
    testCompoundDeterminism();
    testTriggerQueries();
    testJobSystem();
    testFrameAllocator();

    if (gFailures == 0) {
        std::cout << "[PASS] AuditCoreRegression\n";
        return 0;
    }
    return 1;
}
