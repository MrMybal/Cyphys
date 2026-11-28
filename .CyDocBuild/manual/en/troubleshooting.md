---
id: troubleshooting
title: Troubleshooting
description: Resolve configuration, collision and simulation problems.
section: Manual
order: 90
parent: overview
revision: 1
---

## CMake cannot find a package {#cmake}

If `find_package(Cyphys)` fails, check that you ran `cmake --install` and that `CMAKE_PREFIX_PATH` names the installation prefix, not its `include` directory. It must contain `lib/cmake/Cyphys/CyphysConfig.cmake` (or your toolchain's chosen library directory).

If the bridge cannot find Cyprisme, install its compatible CMake package and set `CYPRISME_PREFIX` before using the bridge preset. Standalone presets do not need it. Use matching Debug/Release libraries and compatible compiler/runtime settings.

## A body falls through or a ray misses {#collision}

Check the body's shape and ID. Confirm geometry units, transforms, channel masks and query complexity. Use a normalized ray direction and positive distance. Visibility queries need suitable geometry and an alpha callback that accepts the intended sample.

Enable CCD for fast bodies and use a fixed timestep. `BoxShape` takes half extents. Draw shapes with `IDebugRenderer` to compare physics with rendering.

## Replayed states differ {#determinism}

Compare frame number, fixed timestep, creation order, external forces and system update order. Rebuild with `CYPHYS_DETERMINISTIC=ON` and remove host fast-math overrides. An injected job system must wait for completion and provide valid worker indices.

Universal cross-architecture or cross-compiler parity is not guaranteed. Use a small scene and the [CLI comparison](doc:cli#scenes) to narrow the difference.

## The manual does not open {#manual}

Keep `Documentation.html` beside the complete `DocData/` directory. Open the HTML after downloading or cloning the repository; a GitHub file page displays source rather than executing the reader. Missing scripts or styles usually mean an incomplete copy.

Use the language selector for English/French and Ctrl+K to search. Report reproducible product problems through the [Cyphys issue tracker](https://github.com/MrMybal/Cyphys/issues).
