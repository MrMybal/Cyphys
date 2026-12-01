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
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{5000.0f, 5000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        floorDesc.material.friction = 0.7f;
        (void)world.createBody(floorDesc);

        auto boxShape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
        std::vector<cyphys::BodyId> stack;
        for (int i = 0; i < 20; ++i) {
            cyphys::BodyDesc bd;
            bd.motionType = cyphys::MotionType::Dynamic;
            bd.shape = boxShape;
            bd.transform.translation = {0.0, 0.0, 50.0 + static_cast<double>(i) * 100.0};
            bd.material.friction = 0.7f;
            bd.material.restitution = 0.0f;
            bd.massOverride = 1.0f;
            stack.push_back(world.createBody(bd));
        }

        for (int frame = 0; frame < 300; ++frame) {
            world.step(1.0f / 60.0f);
        }

        const auto topPos = world.getBodyTransform(stack.back()).translation;
        const auto topVel = world.getBodyLinearVelocity(stack.back());
        // Top box center of a 20-box stack (100 cm each) sits at Z = 1950 cm
        CHECK(std::fabs(topPos.x) < 25.0);
        CHECK(std::fabs(topPos.y) < 25.0);
        CHECK(topPos.z > 1900.0 && topPos.z < 1970.0);
        CHECK(cyskalyr::length(topVel) < 10.0f);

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
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{2000.0f, 2000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        (void)world.createBody(floorDesc);

        auto boxShape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});

        cyphys::BodyDesc lightDesc;
        lightDesc.motionType = cyphys::MotionType::Dynamic;
        lightDesc.shape = boxShape;
        lightDesc.transform.translation = {0.0, 0.0, 50.0};
        lightDesc.massOverride = 1.0f;
        auto lightBox = world.createBody(lightDesc);

        cyphys::BodyDesc heavyDesc;
        heavyDesc.motionType = cyphys::MotionType::Dynamic;
        heavyDesc.shape = boxShape;
        heavyDesc.transform.translation = {0.0, 0.0, 150.0};
        heavyDesc.massOverride = 100.0f;
        auto heavyBox = world.createBody(heavyDesc);

        for (int f = 0; f < 180; ++f) {
            world.step(1.0f / 60.0f);
        }

        const auto lightPos = world.getBodyTransform(lightBox).translation;
        const auto heavyPos = world.getBodyTransform(heavyBox).translation;
        CHECK(cyskalyr::isFinite(lightPos) && cyskalyr::isFinite(heavyPos));
        CHECK(lightPos.z > 35.0 && lightPos.z < 65.0);
        CHECK(heavyPos.z > 130.0 && heavyPos.z < 165.0);
    }

    if (gFailures == 0) {
        std::cout << "[PASS] StabilityRegression\n";
        return 0;
    }
    return 1;
}
