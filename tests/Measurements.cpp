#include "cyphys/Cyphys.h"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {

/// n x n grid of 50 cm cells in XY starting at the origin, rolling heights along Z (up to +/-60 cm).
cyphys::cook::MeshInput makeDenseTerrain(int n) {
    cyphys::cook::MeshInput input;
    input.vertices.reserve(static_cast<size_t>((n + 1) * (n + 1)));
    for (int ix = 0; ix <= n; ++ix) {
        for (int iy = 0; iy <= n; ++iy) {
            const float fx = static_cast<float>(ix) * 50.0f;
            const float fy = static_cast<float>(iy) * 50.0f;
            const float fz = 60.0f * std::sin(fy * 0.004f) * std::cos(fx * 0.004f);
            input.vertices.push_back({fx, fy, fz});
        }
    }
    input.indices.reserve(static_cast<size_t>(n * n * 6));
    for (int ix = 0; ix < n; ++ix) {
        for (int iy = 0; iy < n; ++iy) {
            const uint32_t i00 = static_cast<uint32_t>(ix * (n + 1) + iy);
            const uint32_t i10 = i00 + 1;
            const uint32_t i01 = i00 + static_cast<uint32_t>(n + 1);
            const uint32_t i11 = i01 + 1;
            input.indices.push_back(i00); input.indices.push_back(i01); input.indices.push_back(i10);
            input.indices.push_back(i10); input.indices.push_back(i01); input.indices.push_back(i11);
        }
    }
    return input;
}

void benchRaycastsSimd() {
    std::cout << "\n=== 1. BVH4 / BVH8 SIMD Raycast Throughput ===\n";
    auto terrainInput = makeDenseTerrain(48); // 4,608 triangles
    auto mesh = cyphys::cook::cookTriangleMesh(terrainInput).value;
    std::cout << "Mesh: " << mesh->triangles().size() << " tris, BVH8=" << mesh->bvh8Nodes().size()
              << " nodes, BVH4=" << mesh->bvh4Nodes().size() << " nodes\n";

    constexpr int kRayCount = 100000;
    std::vector<cyskalyr::Vec3> origins(kRayCount);
    std::vector<cyskalyr::Vec3> dirs(kRayCount);
    for (int i = 0; i < kRayCount; ++i) {
        const float ox = 50.0f + static_cast<float>((i * 137) % 230) * 10.0f;
        const float oy = 50.0f + static_cast<float>((i * 73) % 230) * 10.0f;
        origins[static_cast<size_t>(i)] = {ox, oy, 1000.0f};
        dirs[static_cast<size_t>(i)] = cyskalyr::normalizeOr(cyskalyr::Vec3{
            0.02f * static_cast<float>((i % 5) - 2), 0.02f * static_cast<float>((i % 7) - 3), -1.0f
        }, cyskalyr::Vec3::zero(), 1e-6f);
    }

    const cyphys::CpuBackend backends[] = {
        cyphys::CpuBackend::scalar,
        cyphys::CpuBackend::sse2,
        cyphys::CpuBackend::avx2,
        cyphys::CpuBackend::avx512,
        cyphys::CpuBackend::neon,
    };

    for (auto b : backends) {
        if (!cyphys::isBackendAvailable(b)) continue;

        auto t0 = std::chrono::steady_clock::now();
        int hits8 = 0;
        for (int i = 0; i < kRayCount; ++i) {
            cyphys::LocalRayHit h{};
            if (mesh->raycastLocal(origins[static_cast<size_t>(i)], dirs[static_cast<size_t>(i)], 2500.0f, h, b)) {
                ++hits8;
            }
        }
        auto t1 = std::chrono::steady_clock::now();
        const double ms8 = std::chrono::duration<double, std::milli>(t1 - t0).count();
        const double mrays8 = (static_cast<double>(kRayCount) / (ms8 * 1e-3)) * 1e-6;

        auto t2 = std::chrono::steady_clock::now();
        int hits4 = 0;
        for (int i = 0; i < kRayCount; ++i) {
            cyphys::LocalRayHit h{};
            if (mesh->raycastBvh4Local(origins[static_cast<size_t>(i)], dirs[static_cast<size_t>(i)], 2500.0f, h, b)) {
                ++hits4;
            }
        }
        auto t3 = std::chrono::steady_clock::now();
        const double ms4 = std::chrono::duration<double, std::milli>(t3 - t2).count();
        const double mrays4 = (static_cast<double>(kRayCount) / (ms4 * 1e-3)) * 1e-6;

        std::cout << "  [" << std::setw(6) << cyphys::backendName(b) << "] "
                  << "BVH8: " << std::fixed << std::setprecision(2) << ms8 << " ms (" << mrays8 << " Mrays/s, hits=" << hits8 << ") | "
                  << "BVH4: " << ms4 << " ms (" << mrays4 << " Mrays/s, hits=" << hits4 << ")\n";
    }
}

void benchScalingMultiCore() {
    std::cout << "\n=== 2. Multi-Core Scaling (640 dynamic bodies across 32 islands x 120 frames) ===\n";
    const size_t threadCounts[] = {1, 2, 4, 8};
    uint64_t refHash = 0;

    for (size_t tc : threadCounts) {
        cyphys::WorkStealingJobSystem pool(tc);
        cyphys::PhysicsWorldConfig cfg;
        cfg.jobSystem = &pool;
        cfg.solver.substeps = 2;
        cfg.solver.velocityIterations = 4;
        cfg.initialBodyCapacity = 700;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{20000.0f, 20000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        (void)world.createBody(floorDesc);

        auto box = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{40.0f, 40.0f, 40.0f});
        for (int isl = 0; isl < 32; ++isl) {
            const double cx = static_cast<double>((isl / 8) - 2) * 800.0;
            const double cy = static_cast<double>((isl % 8) - 4) * 800.0;
            for (int k = 0; k < 20; ++k) {
                cyphys::BodyDesc bd;
                bd.motionType = cyphys::MotionType::Dynamic;
                bd.shape = box;
                bd.transform.translation = {
                    cx + static_cast<double>((k / 2) % 2) * 5.0,
                    cy + static_cast<double>(k % 2) * 90.0,
                    50.0 + static_cast<double>(k / 2) * 85.0,
                };
                (void)world.createBody(bd);
            }
        }

        auto t0 = std::chrono::steady_clock::now();
        for (int f = 0; f < 120; ++f) {
            world.step(1.0f / 60.0f);
        }
        auto t1 = std::chrono::steady_clock::now();
        const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        const uint64_t h = world.stateHash64();
        if (tc == 1) refHash = h;

        std::cout << "  [" << tc << " thread(s)] Total=" << std::fixed << std::setprecision(2) << ms
                  << " ms (" << (ms / 120.0) << " ms/frame), hash=0x" << std::hex << h << std::dec
                  << ((h == refHash) ? " [BIT-EXACT]" : " [MISMATCH!]") << "\n";
    }
}

void benchTenThousandBodies() {
    std::cout << "\n=== 3. 10,000 Rigid Bodies Scene & Memory Footprint ===\n";
    constexpr int kBodies = 10000;
    cyphys::WorkStealingJobSystem pool(0);
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = &pool;
    cfg.solver.substeps = 2;
    cfg.solver.velocityIterations = 4;
    cfg.initialBodyCapacity = kBodies + 16;
    cyphys::PhysicsWorld world(cfg);

    cyphys::BodyDesc floorDesc;
    floorDesc.motionType = cyphys::MotionType::Static;
    floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50000.0f, 50000.0f, 100.0f});
    floorDesc.transform.translation = {0.0, 0.0, -100.0};
    (void)world.createBody(floorDesc);

    auto sphere = std::make_shared<cyphys::SphereShape>(40.0f);
    for (int i = 0; i < kBodies; ++i) {
        cyphys::BodyDesc bd;
        bd.motionType = cyphys::MotionType::Dynamic;
        bd.shape = sphere;
        bd.transform.translation = {
            static_cast<double>(((i / 100) % 50) - 25) * 250.0,
            static_cast<double>((i % 100) - 50) * 250.0,
            100.0 + static_cast<double>(i / 5000) * 120.0,
        };
        (void)world.createBody(bd);
    }

    // Estimate hot SoA memory footprint per body
    const size_t hotBytesPerBody =
        3 * sizeof(double)       // posX/Y/Z
        + 4 * sizeof(float)      // rotX/Y/Z/W
        + 12 * sizeof(float)     // vel, angVel, force, torque
        + 5 * sizeof(float)      // invMass, dampings, gravityFactor, sleepTimer
        + 2 * sizeof(cyskalyr::Mat3) // local/world invInertia
        + 6 * sizeof(uint8_t) + sizeof(uint32_t); // flags + gen

    constexpr int kFrames = 20;
    auto t0 = std::chrono::steady_clock::now();
    for (int f = 0; f < kFrames; ++f) {
        world.step(1.0f / 60.0f);
    }
    auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    std::cout << "  Bodies: " << kBodies << " (" << pool.workerCount() << " workers, SIMD="
              << cyphys::backendName(cyphys::resolveBackend()) << ")\n"
              << "  Hot SoA memory/body: ~" << hotBytesPerBody << " bytes ("
              << std::fixed << std::setprecision(2)
              << (static_cast<double>(hotBytesPerBody * kBodies) / (1024.0 * 1024.0)) << " MiB total)\n"
              << "  " << kFrames << " frames: " << ms << " ms (" << (ms / kFrames) << " ms/frame)\n";
}

} // namespace

int main() {
    std::cout << "Cyphys v" << cyphys::versionString() << " Measurements (Resolved SIMD: "
              << cyphys::backendName(cyphys::resolveBackend()) << ")\n";
    benchRaycastsSimd();
    benchScalingMultiCore();
    benchTenThousandBodies();
    return 0;
}
