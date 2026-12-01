---
id: worlds
title: Large worlds and moving grids
description: Preserve precision and transfer bodies between moving frames.
section: Manual
order: 50
parent: simulation
revision: 2
---

## Global and local coordinates {#coordinates}

A world position is a `cyskalyr::DVec3` (f64, cm) and a body pose a `cyskalyr::WorldRigidTransform` (f64 translation, f32 rotation). Each solver island has an origin (`Island::origin`): nearby positions are converted to f32 relative to it (`cyskalyr::toCameraRelative`), keeping the solver's work near a local origin. For integer sectors over very large distances, use CySkalyr's `cyskalyr/lwc/Sectors.h` (sectors of 65 536 cm).

Keep global positions in f64 throughout integration. Converting them to single precision before passing them to Cyphys loses detail the solver cannot recover. Use positions relative to the camera for a float-based renderer.

## Create a moving interior {#grid}

`LocalPhysicsGrid`, in `cyphys/dynamics/LocalPhysicsGrid.h`, owns a local `PhysicsWorld` plus a global grid transform and velocities. Use it for a ship, train or elevator.

1. Configure `LocalGridConfig::initialTransform`, velocities and `localGravity`.
2. Create interior bodies in `grid.localWorld()` using grid-local coordinates.
3. Advance with fixed `grid.step(dt)`; it advances the frame and its local simulation.
4. Use `localToWorld`, `worldToLocal`, `localVelocityToWorld` and `worldVelocityToLocal` to exchange state with the global world.

`inertialTransferFactor` controls the fraction of grid linear acceleration applied as fictitious acceleration inside. Set grid acceleration explicitly as your movement model changes.

## Transfer a body {#transfer}

`transferBodyToWorld(localBodyId, globalWorld)` moves a local body out. `transferBodyFromWorld(globalBodyId, globalWorld)` moves one in. Keep the returned destination ID and update host references; the source body is removed.

Conversions include rotation, translation and the angular-velocity contribution to linear velocity. Do not add grid motion a second time in the host. The `LargeWorldSpaceShipGrid` example illustrates distant and fast-moving frames.
