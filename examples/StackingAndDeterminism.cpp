#include "cyphys/Cyphys.h"

#include <iomanip>
#include <iostream>
#include <vector>

int main() {
    auto runTower = [](cyphys::IJobSystem& js) {
        cyphys::PhysicsWorldConfig cfg;
        cfg.jobSystem = &js;
        cfg.solver.substeps = 4;
        cfg.solver.velocityIterations = 8;
        cfg.solver.relaxationIterations = 2;
        cyphys::PhysicsWorld world(cfg);

        cyphys::BodyDesc floorDesc;
        floorDesc.motionType = cyphys::MotionType::Static;
        floorDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{4000.0f, 4000.0f, 100.0f});
        floorDesc.transform.translation = {0.0, 0.0, -100.0};
        floorDesc.material.friction = 0.7f;
        (void)world.createBody(floorDesc);

        auto box = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
        cyphys::BodyId topBox = cyphys::BodyId::invalid();
        for (int i = 0; i < 20; ++i) {
            cyphys::BodyDesc bd;
            bd.motionType = cyphys::MotionType::Dynamic;
            bd.shape = box;
            bd.transform.translation = {0.0, 0.0, 50.0 + 100.0 * static_cast<double>(i)};
            bd.material.friction = 0.7f;
            bd.massOverride = 1.0f;
            topBox = world.createBody(bd);
        }

        for (int f = 0; f < 300; ++f) {
            world.step(1.0f / 60.0f);
        }
        return std::make_pair(world.stateHash64(), world.getBodyTransform(topBox).translation);
    };

    cyphys::SerialJobSystem serial;
    cyphys::WorkStealingJobSystem pool(4);

    const auto [h1, p1] = runTower(serial);
    const auto [h4, p4] = runTower(pool);

    std::cout << "20-Box Tower (300 frames @ 60 Hz):\n"
              << "  1T: topZ=" << std::fixed << std::setprecision(4) << p1.z << " cm"
              << ", hash=0x" << std::hex << h1 << std::dec << "\n"
              << "  4T: topZ=" << std::fixed << std::setprecision(4) << p4.z << " cm"
              << ", hash=0x" << std::hex << h4 << std::dec << "\n"
              << "  Bit-exact match: " << ((h1 == h4) ? "YES" : "NO") << "\n";
    return (h1 == h4) ? 0 : 1;
}
