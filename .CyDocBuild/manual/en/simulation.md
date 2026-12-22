---
id: simulation
title: Bodies and simulation
description: Advance bodies, tune the solver and control determinism.
section: Manual
order: 30
parent: overview
revision: 2
---

## Create and update bodies {#bodies}

Include `cyphys/world/PhysicsWorld.h` or `cyphys/Cyphys.h`. Create a world with `PhysicsWorldConfig`, then call `createBody(const BodyDesc&)`. `BodyDesc` selects Static, Kinematic or Dynamic motion, shared collision shapes, transform, velocity, material and collision filter.

`BoxShape` dimensions are half extents. A sphere takes a radius. Set `massOverride` positive to override the mass derived from volume and density. Enable `enableCcd` for fast bodies when discrete collision could miss thin obstacles.

Keep the returned generational `BodyId`; check `isBodyValid(id)` when uncertain. Use `destroyBody(id)` to remove it. Change transforms and velocities through world methods. Forces act over simulation time; impulses change momentum immediately. Avoid concurrently mutating a world while it steps.

Move a Kinematic body with its velocities: it goes exactly where they take it in the step, and carries, pushes or holds what touches it or is jointed to it. `setBodyTransform` teleports it: nothing is carried along.

## Fixed timestep and solver {#step}

Call `step(float dt)` with a fixed positive timestep, for example `1.0f / 60.0f`. Accumulate elapsed display time in the host and run the required number of fixed steps. Rendering frequency must not change the sequence of simulation timesteps. A step that is zero, negative, infinite or NaN is ignored, by the world and by every system.

`PhysicsWorldConfig::solver` controls substeps, velocity iterations, relaxation, contact frequency and damping. The TGS Soft solver integrates velocity, warm-starts contacts, solves normal and Coulomb friction impulses, then integrates position and relaxes residual bias. More iterations increase CPU work.

## Determinism {#determinism}

Keep `CYPHYS_DETERMINISTIC=ON`. The build uses `/fp:strict` with MSVC or `-fno-fast-math -ffp-contract=off` with GCC/Clang. Do not override these with fast-math options.

Replay the same creation order, timestep and input stream. `stateHash64()` hashes active body state for comparisons; to come back to a moment, [save the state](#saves). Compare matching frames and build settings. Thread-count and SIMD/Scalar regression coverage does not establish parity across every compiler, CPU architecture or external gameplay system.

## Save and restore a state {#saves}

`PhysicsWorld::saveState` writes everything the next steps depend on: bodies, sleep, free slots, pairs, the impulses the contacts start from, the contact events under way. After `restoreState` the simulation goes on exactly as it did, to the last bit, in the same world or in another one, for any number of threads: a network game can roll back and play its last ticks again, a game can save and load. `JointManager`, `VehicleController`, `CharacterController`, `XpbdSoftBody`, `Ragdoll`, `SkeletalPhysicsInstance`, `FractureCluster` and `LocalPhysicsGrid` have the same two functions. Restore in the order you saved.

```cpp
cyphys::SavedState state;
cyphys::StateWriter out(state);
world.saveState(out);
joints.saveState(out);
car.saveState(out);

cyphys::StateReader in(state);
if (!world.restoreState(in) || !joints.restoreState(in) || !car.restoreState(in)) {
    // refused: the state is cut, damaged or of another version
}
```

- Settings are not saved: restore into objects made with the same ones (the solver settings, the same wheels, the same bones). The contact listener and the step hooks stay as they are.
- Objects that own bodies or joints and were made after the save (a ragdoll, a skeleton, a fracture cluster) must be destroyed **before** the world is restored: their ids will be given to other bodies. One destroyed since the save must be built again first, then restored.
- `SavedState` keeps the shapes by pointer. To write it to a file, write `bytes`, and what names each shape of `shapes` in your game, in order; fill `shapes` in the same order when you read it. The bytes may come from the network: a state that does not fit is refused and changes nothing.
- A mesh deformed in place is not in the state: give it back its form, then restore the world.

Two equal simulations have equal bytes, so comparing them finds a desynchronisation that `stateHash64()` would only show later. Coming back costs what changed: with 20,000 static bodies and 100 moving ones, about 0.4 ms to save (6 MB) and 1 ms to come back.

## Public operations {#api}

| Operation | Purpose |
| --- | --- |
| `getBodyTransform`, `setBodyTransform` | Read or replace a world transform. |
| `setBodyLinearVelocity`, `setBodyAngularVelocity` | Set velocities. |
| `applyForce`, `applyTorque` | Add continuous force or torque. |
| `applyImpulse`, `applyImpulseAtPoint` | Apply an impulse. |
| `wakeBody`, `isBodySleeping` | Control or inspect sleep state. |
| `saveState`, `restoreState` | [Save a state and come back to it](#saves). |
| `queries()` | Access [scene queries](doc:queries). |
