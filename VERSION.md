# Cyphys 0.4.0

Source version: **0.4.0**. No Alpha, Beta or Stable designation is established for this version.

## Available in the source tree

- Standalone C++20 Runtime and Cook targets, a CLI, examples and CMake package exports.
- Rigid bodies, collision shapes and queries, TGS Soft solving, CCD and joints.
- Large World Coordinates, moving local grids and runtime SIMD dispatch.
- Character, ragdoll, vehicle, XPBD cloth/rope and fracture systems.
- Optional integration with Cyprisme and a bilingual offline manual generated with CyDoc 0.2.0.
- Optional CyInsightLib tracing of Cyphys' own code (`CYPHYS_TRACE`, OFF by default).

## Changes in 0.4.0: faster solver and broad phase, tracing, Cyngine dependency update

- **Requires CySkalyr 0.11.1** (`find_package(CySkalyr 0.11.1)`) and through it **CySokl 0.3.1**, in static or shared form; the Cyprisme bridge is built and tested with **Cyprisme 0.6.1**. With a shared CySkalyr, the libraries loaded are now `cyskalyr` 0.11 and `cysokl` 0.3 (their SOVERSION changed): rebuild against the new prefixes.
- **Results change at default settings.** `SolverSettings::velocityIterations` is now 1 (was 6) and `allowedPenetration` 0.02 cm (was 0.2): a 16-layer stack no longer settles 3 cm, for about a third of the frame less per iteration removed (`docs/PerformanceVsJolt.md`). To keep the results of 0.3.x, set the former values; the regression fingerprints are computed that way and are unchanged.
- **Solver.** Islands of at least `SolverSettings::parallelIslandMinConstraints` constraints (contact manifolds plus joints, 128 by default, new field) are solved with graph colouring, on every worker or on one thread for medium islands; the result is the same for any thread count. Contacts are solved four at a time (SSE2, NEON or scalar, bit-exact with the scalar build). `SubstepConstraintHooks` accepts optional subset hooks (`prepareSubset`, `warmStartSubset`, `solveVelocitySubset`, `positionsUpdatedSubset`, `finalizeSubset`) so that the joints of one colour run concurrently.
- **Collision.** Broad-phase pairs are kept between steps and only the proxies that moved are queried again (same pair set); static trees are rebuilt when they changed, dynamic trees when one leaf in eight left its fat bounds; the pair and query trees are updated in two tasks; box-box pairs cache their separating axis. `joint_grid` at 8 threads: 13.9 → 2.7 ms; `pyramid`: 12.8 → 2.2 ms.
- **Tracing (optional).** `-DCYPHYS_TRACE=ON` instruments Cyphys' own Runtime, Cook, bridge and CLI with CyInsightLib 0.1.1 (public repository, pinned to tag `v0.1.1`, commit `bc84472`); `cyphys_cli --trace=<file.cytrace> <command>` writes a capture. OFF, the default, compiles the macros out and links no runtime. See `docs/Tracing.md`.
- **Comparison benchmark.** `bench/compare` measures Cyphys against Jolt Physics on the same scenes; `docs/PerformanceVsJolt.md` reports where the time goes.
- Fixes found while validating this release: GCC refused to compile `src/dynamics/Solver.cpp` (a member named like the lambda whose type it held), and with libstdc++ each step made two heap allocations (two `parallelFor` lambdas captured 24 bytes, more than `std::function` keeps in place). Both are fixed; `cyphys_zero_alloc_audit` passes on Linux again.

## Changes in 0.3.1: installation fix

- The installed `cyphys_cli` of the shared-CySkalyr Linux prefix of 0.3.0 did not start: it had no run path, and found neither CySkalyr's library nor the copies installed beside it. The installations were reported as checked; for 0.3.0 that check built and ran a consumer of the libraries against each prefix, but did not run the installed tool, so the failure went unseen. It now finds `libcyskalyr` and `libcysokl` in their own prefixes through its run path, and the Linux prefix holds no copy of them any more.
- On Windows, copies of `cyskalyr.dll` and `cysokl.dll` stay next to `cyphys_cli.exe`. Never put this `bin/` on an application's `PATH` (see `docs/ConsumerHandoff.md`).
- `cyphys_cli --version` prints the version. `scripts/validate.py` checks every installation: the version announced to CMake, the installed tool, and `ldd` on Linux.
- No other change: the libraries, their API and their results are those of 0.3.0.

## Changes in 0.3.0: no batch maths of its own

- Requires CySkalyr 0.10 (`find_package(CySkalyr 0.10)`). The poses of a moving grid and of a skeleton's bind pose are composed with CySkalyr's frame functions (`frame * pose`, `relativeToFrame`), whose f64 rotation keeps `LocalPhysicsGrid::localToWorld` and `worldToLocal` inverse to each other far from the grid's centre.
- The public batch functions of `cyphys/core/Cpu.h` are removed: `cyphys::simd::mulAddFloat`, `dotFloat`, `intersectRayAabb4` and `intersectRayAabb8`. Use CySkalyr's batch kernels (`cyskalyr/batch/Kernels.h`), such as `intersectAabbs`. CPU detection (`CpuBackend`, `detectCpuFeatures`, `resolveBackend`, `backendName`) stays.
- Internally, Cyphys' maths library is gone and batch work uses CySkalyr's kernels; Cyphys keeps one kernel of its own, the 8-box overlap test of a BVH8 node where AVX2 runs. Results are unchanged.

## Changes in 0.2.0: Cyngine's common base

- Built on CySokl 0.2 and CySkalyr 0.9 (`find_package(CySkalyr 0.9)`), in static or shared form, with Cyprisme 0.4 for the bridge.
- Cyngine's frame and unit: +X forward, +Y right, +Z up (left-handed), 1 unit = 1 cm. Gravity is (0, 0, -981); forces in kg·cm/s², inertia in kg·cm², densities in kg/cm³ (`cyphys/core/Units.h`).
- The public API uses CySkalyr's types: `cyskalyr::Vec3`, `DVec3`, `Quat`, `Mat3`, `Mat4`, `Aabb`, `DAabb`, `RigidTransform` (local frames) and `WorldRigidTransform` (world poses: f64 translation, f32 rotation). Cyphys' own maths types and the `cyphys/math/` headers are removed, as are `IslandFrame` (now `Island::origin`, `XpbdSoftBody::origin()`) and `SectorCoord` (CySkalyr's `lwc/Sectors.h`).
- `.cyphys` format version 2. Version 1 files (Y up, metres) are refused with `UnsupportedVersion`: cook them again.

## Earlier behaviour and API changes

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
