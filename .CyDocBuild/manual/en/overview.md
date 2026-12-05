---
id: overview
title: Cyphys
description: Choose a workflow for the C++20 physics engine.
section: Manual
order: 0
revision: 6
---

Cyphys 0.5.0 is a C++20 3D physics library for games, engines and tools. Runtime and Cook are built on Cyngine's common base, CySokl 0.3.1 (core types) and CySkalyr 0.12.0 (maths), and need nothing else. Rendering remains the responsibility of your host application.

## Start here {#start}

1. [Build and run a first scene](doc:quickstart).
2. [Link Cyphys to your application](doc:integration).
3. [Control bodies and the simulation](doc:simulation).
4. [Query collisions and visibility](doc:queries).

For moving interiors, read [large worlds and local grids](doc:worlds). Add [characters, vehicles and other systems](doc:systems) when needed. Prepare collision assets with [cooking and serialization](doc:cooking), or use the [command-line tool](doc:cli).

## Frame, units and types {#units}

Cyphys works in Cyngine's frame and unit, like every Cyngine library: +X forward, +Y right, +Z up (left-handed), and 1 unit = 1 cm. Masses are in kg, times in s and angles in radians. Default gravity is (0, 0, -981) cm/s²; forces are in kg·cm/s² (1 N = 100) and moments of inertia in kg·cm². `cyphys/core/Units.h` lists every derived unit.

The API takes and returns CySkalyr's types: `cyskalyr::Vec3` for local points and directions, `cyskalyr::DVec3` for world positions (f64), `cyskalyr::Quat`, `cyskalyr::Aabb` / `cyskalyr::DAabb` for bounds, `cyskalyr::RigidTransform` for local frames and `cyskalyr::WorldRigidTransform` (f64 translation, f32 rotation) for body poses.

## Components {#components}

| Target | Purpose |
| --- | --- |
| `Cyphys::Runtime` | Physics worlds, collision queries, solver, joints and gameplay systems. |
| `Cyphys::Cook` | Shape cooking, BVH construction and the `.cyphys` codec; links Runtime. |
| `Cyphys::Cyphys` | Convenience target combining Runtime and Cook. |
| `Cyphys::CyprismeBridge` | Optional bridge requiring a separately installed Cyprisme package. |

The CLI is built by default. Tests, examples, measurements and the Cyprisme bridge are opt-in. No Unreal plugin is included. CMake explicitly rejects ARM64EC.

## License and scope {#license}

Cyphys is MIT licensed, Copyright © 2026 MrMybal CyberAlien. The manual reader uses CyDoc 0.2.0 under its own MIT license and bundled notices. Node.js is needed only to regenerate documentation.

Windows x64 is the locally exercised build path. Other targets need validation on their intended devices. Determinism assumes strict floating-point compilation and controlled inputs; see [simulation](doc:simulation#determinism). If a workflow fails, start with [troubleshooting](doc:troubleshooting).
