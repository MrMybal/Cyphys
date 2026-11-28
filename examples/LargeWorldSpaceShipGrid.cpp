#include "cyphys/Cyphys.h"

#include <iomanip>
#include <iostream>

int main() {
    cyphys::LocalGridConfig gridCfg;
    gridCfg.initialTransform.position = {1.0e11, -2.5e10, 5.0e10}; // 10^8 km from world origin!
    gridCfg.initialLinearVelocity = {20000.0f, 0.0f, 0.0f};        // 20 km/s orbital speed!
    gridCfg.localGravity = {0.0f, -9.81f, 0.0f};
    gridCfg.worldConfig.workerThreads = 2;

    cyphys::LocalPhysicsGrid ship(gridCfg);

    cyphys::BodyDesc deck;
    deck.motionType = cyphys::MotionType::Static;
    deck.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{15.0f, 0.5f, 15.0f});
    deck.transform.position = {0.0, -0.5, 0.0};
    (void)ship.localWorld().createBody(deck);

    cyphys::BodyDesc crateDesc;
    crateDesc.motionType = cyphys::MotionType::Dynamic;
    crateDesc.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{0.5f, 0.5f, 0.5f});
    crateDesc.transform.position = {0.0, 1.5, 0.0};
    auto crate = ship.localWorld().createBody(crateDesc);

    for (int f = 0; f < 120; ++f) {
        ship.step(1.0f / 60.0f);
    }

    const auto shipPos = ship.gridTransform().position;
    const auto crateLocal = ship.localWorld().getBodyTransform(crate).position;

    cyphys::PhysicsWorldConfig spaceCfg;
    spaceCfg.gravity = cyphys::Vec3::zero();
    spaceCfg.workerThreads = 1;
    cyphys::PhysicsWorld deepSpace(spaceCfg);

    auto spaceCrate = ship.transferBodyToWorld(crate, deepSpace);
    const auto spaceVel = deepSpace.getBodyLinearVelocity(spaceCrate);

    std::cout << "LargeWorldSpaceShipGrid (10^8 km @ 20,000 m/s):\n"
              << "  Ship LWC X: " << std::fixed << std::setprecision(1) << shipPos.x << " m\n"
              << "  Crate local Y on deck: " << std::setprecision(4) << crateLocal.y << " m\n"
              << "  Ejected crate world Vx: " << std::setprecision(2) << spaceVel.x << " m/s\n";
    return 0;
}
