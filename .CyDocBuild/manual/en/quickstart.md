---
id: quickstart
title: Build and run
description: Compile the library and run a first simulation.
section: Manual
order: 10
parent: overview
revision: 4
---

## Requirements {#requirements}

Use CMake 3.24 or later and a C++20 compiler. Windows presets require Visual Studio 2022 with the C++ workload. Run commands from the repository root with CMake on PATH. Runtime and Cook require no third-party download during configuration; they find CySokl 0.3.1 and CySkalyr 0.12.0 through `CMAKE_PREFIX_PATH`, by default in the sibling `CySokl/build/install` and `CySkalyr/build/install` checkouts.

## Build on Windows {#build}

```sh
cmake --preset windows-x64-tests
cmake --build --preset windows-x64-tests --parallel
ctest --test-dir build/windows-x64-tests -C Release --output-on-failure
```

Executables are written to `build/windows-x64-tests/Release/`. Run `cyphys_cli` there without arguments to display its commands.

For Ninja and a compatible compiler, use `portable-tests` for configuration and build, then `ctest --test-dir build/portable-tests --output-on-failure`. This route does not establish that every host platform has been exercised.

## First scene {#first-scene}

Link this program to `Cyphys::Cyphys` as described in [integration](doc:integration). It drops a sphere onto a static floor and prints its final height.

```cpp
#include <cyphys/Cyphys.h>
#include <iostream>
#include <memory>

int main() {
    cyphys::PhysicsWorldConfig config;
    config.workerThreads = 1;
    cyphys::PhysicsWorld world(config);
    cyphys::BodyDesc floor;
    floor.motionType = cyphys::MotionType::Static;
    floor.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{1000, 1000, 100}); // half extents, cm
    floor.transform.translation = {0, 0, -100};
    (void)world.createBody(floor);
    cyphys::BodyDesc sphere;
    sphere.shape = std::make_shared<cyphys::SphereShape>(50.0f);
    sphere.transform.translation = {0, 0, 300};
    const auto id = world.createBody(sphere);
    for (int frame = 0; frame < 300; ++frame) world.step(1.0f / 60.0f);
    std::cout << world.getBodyTransform(id).translation.z << '\n';
}
```

The sphere (radius 50 cm) should settle with its centre near 50 cm above the floor. Lengths are in centimetres and +Z is up; see [frame, units and types](doc:overview#units).

## Examples {#examples}

Reconfigure with `-DCYPHYS_BUILD_EXAMPLES=ON`, then build. The examples demonstrate stacking and determinism, Simple/Complex/Visibility queries, moving local grids, and ragdolls with vehicles. Continue with [simulation control](doc:simulation).
