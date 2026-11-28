#include "cyphys/collision/Primitives.h"
#include "cyphys/world/PhysicsWorld.h"

#include <cmath>
#include <iostream>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] StabilityRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

} // namespace

int main() {
    // 1. Tower of 20 boxes: stable without collapse, minimal jitter, settles to sleep!
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 2;
        cfg.solver.substeps = 4;
        cfg.solver.velocityIterations = 8;
        cfg.solver.relaxationIterations = 2;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{50.0f, 1.0f, 50.0f});
        floorDesc.transform.position = {0.0, -1.0, 0.0};
        floorDesc.material.friction = 0.7f;
        (void)world.createBody(floorDesc);

        auto boxShape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.5f, 0.5f, 0.5f});
        std::vector<cyphys::BodyId> stack;
        for (int i = 0; i < 20; ++i) {
            cyphys::BodyDesc bd;
            bd.motionType = cyphys::MotionType::Dynamic;
            bd.shape = boxShape;
            bd.transform.position = {0.0, 0.5 + static_cast<double>(i) * 1.0, 0.0};
            bd.material.friction = 0.7f;
            bd.material.restitution = 0.0f;
            bd.massOverride = 1.0f;
            stack.push_back(world.createBody(bd));
        }

        for (int frame = 0; frame < 300; ++frame) {
            world.step(1.0f / 60.0f);
        }

        const auto topPos = world.getBodyTransform(stack.back()).position;
        const auto topVel = world.getBodyLinearVelocity(stack.back());
        // Top box center of a 20-box stack (1m each) sits at Y = 19.5m
        CHECK(std::fabs(topPos.x) < 0.25);
        CHECK(std::fabs(topPos.z) < 0.25);
        CHECK(topPos.y > 19.0 && topPos.y < 19.7);
        CHECK(topVel.length() < 0.1f);

        // Verify lock-free snapshot matches world body count
        const auto snap = world.readSnapshot();
        CHECK(snap.count == 21);
        CHECK(snap.stepIndex == 300);

        // Verify sleeping kicked in after 5 seconds of stillness
        int sleepingCount = 0;
        for (auto id : stack) {
            if (world.isBodySleeping(id)) ++sleepingCount;
        }
        CHECK(sleepingCount == 20);
    }

    // 2. Extreme mass ratio 1:100 (100 kg box stacked on 1 kg box on static floor)
    {
        cyphys::PhysicsWorldConfig cfg;
        cfg.workerThreads = 1;
        cfg.solver.substeps = 4;
        cfg.solver.velocityIterations = 8;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{20.0f, 1.0f, 20.0f});
        floorDesc.transform.position = {0.0, -1.0, 0.0};
        (void)world.createBody(floorDesc);

        auto boxShape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.5f, 0.5f, 0.5f});

        cyphys::BodyDesc lightDesc;
        lightDesc.motionType = cyphys::MotionType::Dynamic;
        lightDesc.shape = boxShape;
        lightDesc.transform.position = {0.0, 0.5, 0.0};
        lightDesc.massOverride = 1.0f;
        auto lightBox = world.createBody(lightDesc);

        cyphys::BodyDesc heavyDesc;
        heavyDesc.motionType = cyphys::MotionType::Dynamic;
        heavyDesc.shape = boxShape;
        heavyDesc.transform.position = {0.0, 1.5, 0.0};
        heavyDesc.massOverride = 100.0f;
        auto heavyBox = world.createBody(heavyDesc);

        for (int f = 0; f < 180; ++f) {
            world.step(1.0f / 60.0f);
        }

        const auto lightPos = world.getBodyTransform(lightBox).position;
        const auto heavyPos = world.getBodyTransform(heavyBox).position;
        CHECK(lightPos.isFinite() && heavyPos.isFinite());
        CHECK(lightPos.y > 0.35 && lightPos.y < 0.65);
        CHECK(heavyPos.y > 1.30 && heavyPos.y < 1.65);
    }

    if (gFailures == 0) {
        std::cout << "[PASS] StabilityRegression\n";
        return 0;
    }
    return 1;
}
