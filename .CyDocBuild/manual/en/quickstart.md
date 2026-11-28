---
id: quickstart
title: Build and run
description: Compile the library and run a first simulation.
section: Manual
order: 10
parent: overview
revision: 1
---

## Requirements {#requirements}

Use CMake 3.24 or later and a C++20 compiler. Windows presets require Visual Studio 2022 with the C++ workload. Run commands from the repository root with CMake on PATH. Runtime and Cook require no third-party download during configuration.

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
    floor.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{10, 1, 10});
    floor.transform.position = {0, -1, 0};
    (void)world.createBody(floor);
    cyphys::BodyDesc sphere;
    sphere.shape = std::make_shared<cyphys::SphereShape>(0.5f);
    sphere.transform.position = {0, 3, 0};
    const auto id = world.createBody(sphere);
    for (int frame = 0; frame < 300; ++frame) world.step(1.0f / 60.0f);
    std::cout << world.getBodyTransform(id).position.y << '\n';
}
```

The sphere should settle near a center height of 0.5 metres. Use metres, seconds and consistent mass units throughout your scene.

## Examples {#examples}

Reconfigure with `-DCYPHYS_BUILD_EXAMPLES=ON`, then build. The examples demonstrate stacking and determinism, Simple/Complex/Visibility queries, moving local grids, and ragdolls with vehicles. Continue with [simulation control](doc:simulation).
