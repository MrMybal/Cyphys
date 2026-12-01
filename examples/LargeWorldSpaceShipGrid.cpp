#include "cyphys/Cyphys.h"

#include <iomanip>
#include <iostream>

int main() {
    cyphys::LocalGridConfig gridCfg;
    gridCfg.initialTransform.translation = {5.0e12, 1.0e13, -2.5e12}; // 10^8 km from world origin!
    gridCfg.initialLinearVelocity = {0.0f, 2.0e6f, 0.0f};          // 20 km/s orbital speed!
    gridCfg.localGravity = {0.0f, 0.0f, -981.0f};
    gridCfg.worldConfig.workerThreads = 2;

    cyphys::LocalPhysicsGrid ship(gridCfg);

    cyphys::BodyDesc deck;
    deck.motionType = cyphys::MotionType::Static;
    deck.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{1500.0f, 1500.0f, 50.0f});
    deck.transform.translation = {0.0, 0.0, -50.0};
    (void)ship.localWorld().createBody(deck);

    cyphys::BodyDesc crateDesc;
    crateDesc.motionType = cyphys::MotionType::Dynamic;
    crateDesc.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{50.0f, 50.0f, 50.0f});
    crateDesc.transform.translation = {0.0, 0.0, 150.0};
    auto crate = ship.localWorld().createBody(crateDesc);

    for (int f = 0; f < 120; ++f) {
        ship.step(1.0f / 60.0f);
    }

    const auto shipPos = ship.gridTransform().translation;
    const auto crateLocal = ship.localWorld().getBodyTransform(crate).translation;

    cyphys::PhysicsWorldConfig spaceCfg;
    spaceCfg.gravity = cyskalyr::Vec3::zero();
    spaceCfg.workerThreads = 1;
    cyphys::PhysicsWorld deepSpace(spaceCfg);

    auto spaceCrate = ship.transferBodyToWorld(crate, deepSpace);
    const auto spaceVel = deepSpace.getBodyLinearVelocity(spaceCrate);

    std::cout << "LargeWorldSpaceShipGrid (10^8 km @ 20 km/s):\n"
              << "  Ship LWC Y: " << std::fixed << std::setprecision(1) << shipPos.y << " cm\n"
              << "  Crate local Z on deck: " << std::setprecision(4) << crateLocal.z << " cm\n"
              << "  Ejected crate world Vy: " << std::setprecision(2) << spaceVel.y << " cm/s\n";
    return 0;
}
