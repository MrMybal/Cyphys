# Cyphys 0.1.0

Source version: **0.1.0**. No Alpha, Beta or Stable designation is established for this version.

## Available in the source tree

- Standalone C++20 Runtime and Cook targets, a CLI, examples and CMake package exports.
- Rigid bodies, collision shapes and queries, TGS Soft solving, CCD and joints.
- Large World Coordinates, moving local grids and runtime SIMD dispatch.
- Character, ragdoll, vehicle, XPBD cloth/rope and fracture systems.
- Optional integration with Cyprisme and a bilingual offline manual generated with CyDoc 0.2.0.

## Behaviour and API changes in the working tree

- `readSnapshot()` is a single-consumer triple buffer published once per `step()`; `createBody` no longer publishes.
- Contact events are emitted once per body pair; `onContactRemoved` receives the pair; `normalImpulse` is the impulse summed over substeps and `approachSpeed` is measured before the solve.
- Bodies honour their shape's center of mass; restitution, friction release, speculative contacts and soft joints (`stiffnessHertz`, `dampingRatio`) follow Box2D v3 semantics.
- `JointDesc::collideConnected = false` now disables collisions between the jointed bodies (`PhysicsWorld::addCollisionExclusion`), until the joint is destroyed or breaks.
- `SubstepConstraintHooks` callbacks take an `IslandSolveContext`. Raycasts on compounds report the child in `childIndex` and keep the triangle/face in `subIndex`. Mesh/heightfield/broad-phase query callbacks take a `FunctionRef`.
- Vehicles accept `throttle` in [-1, 1] (reverse). Kinematic skeletal bones are driven by velocity only. Ragdolls and skeletal assets no longer block their own channel; different characters collide.
- Raycasts and shape casts skip trigger bodies (`BodyDesc::isTrigger` or `ShapeFlag_Trigger`) unless `QueryFilter::includeTriggers` is set; overlaps still report them. `QueryFilter::ignoreFn` rejects bodies inside the query, and `SceneQueries::queryAabb` is the locked broad-phase query.
- Consumers of a deterministic build may not compile with `/fp:fast` or `-ffast-math` (compile-time error).

## Known limitations

- Windows x64 is the locally exercised build target. Other build paths exist; this version's documentation does not certify Linux, macOS or Android execution.
- Determinism depends on strict floating-point settings, identical scene inputs and a fixed timestep. Cross-architecture or cross-compiler parity is not promised.
- ARM64EC is explicitly rejected by CMake. No Unreal plugin is shipped in this repository.
- The Cyprisme bridge requires a separately installed compatible Cyprisme package.
- No bug-by-bug list accompanies these notes. Consult the [issue tracker](https://github.com/MrMybal/Cyphys/issues) for reports.
