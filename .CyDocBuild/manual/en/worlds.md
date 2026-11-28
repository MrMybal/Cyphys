---
id: worlds
title: Large worlds and moving grids
description: Preserve precision and transfer bodies between moving frames.
section: Manual
order: 50
parent: simulation
revision: 1
---

## Global and local coordinates {#coordinates}

`WorldPos` stores a double-precision global position. `SectorCoord` combines integer sectors and local offsets for distant locations. Solver islands use an `IslandFrame` to convert nearby positions to local float coordinates, keeping SIMD work near the local origin.

Keep global positions in `WorldPos` throughout integration. Converting them to single precision before passing them to Cyphys loses detail the solver cannot recover. Use relative positions for a float-based renderer.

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
