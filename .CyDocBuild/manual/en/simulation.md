---
id: simulation
title: Bodies and simulation
description: Advance bodies, tune the solver and control determinism.
section: Manual
order: 30
parent: overview
revision: 1
---

## Create and update bodies {#bodies}

Include `cyphys/world/PhysicsWorld.h` or `cyphys/Cyphys.h`. Create a world with `PhysicsWorldConfig`, then call `createBody(const BodyDesc&)`. `BodyDesc` selects Static, Kinematic or Dynamic motion, shared collision shapes, transform, velocity, material and collision filter.

`BoxShape` dimensions are half extents. A sphere takes a radius. Set `massOverride` positive to override the mass derived from volume and density. Enable `enableCcd` for fast bodies when discrete collision could miss thin obstacles.

Keep the returned generational `BodyId`; check `isBodyValid(id)` when uncertain. Use `destroyBody(id)` to remove it. Change transforms and velocities through world methods. Forces act over simulation time; impulses change momentum immediately. Avoid concurrently mutating a world while it steps.

## Fixed timestep and solver {#step}

Call `step(float dt)` with a fixed positive timestep, for example `1.0f / 60.0f`. Accumulate elapsed display time in the host and run the required number of fixed steps. Rendering frequency must not change the sequence of simulation timesteps.

`PhysicsWorldConfig::solver` controls substeps, velocity iterations, relaxation, contact frequency and damping. The TGS Soft solver integrates velocity, warm-starts contacts, solves normal and Coulomb friction impulses, then integrates position and relaxes residual bias. More iterations increase CPU work.

## Determinism {#determinism}

Keep `CYPHYS_DETERMINISTIC=ON`. The build uses `/fp:strict` with MSVC or `-fno-fast-math -ffp-contract=off` with GCC/Clang. Do not override these with fast-math options.

Replay the same creation order, timestep and input stream. `stateHash64()` hashes active body state for comparisons; it is not a saved simulation or a complete gameplay-state serializer. Compare matching frames and build settings. Thread-count and SIMD/Scalar regression coverage does not establish parity across every compiler, CPU architecture or external gameplay system.

## Public operations {#api}

| Operation | Purpose |
| --- | --- |
| `getBodyTransform`, `setBodyTransform` | Read or replace a world transform. |
| `setBodyLinearVelocity`, `setBodyAngularVelocity` | Set velocities. |
| `applyForce`, `applyTorque` | Add continuous force or torque. |
| `applyImpulse`, `applyImpulseAtPoint` | Apply an impulse. |
| `wakeBody`, `isBodySleeping` | Control or inspect sleep state. |
| `queries()` | Access [scene queries](doc:queries). |
