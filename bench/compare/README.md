# cyphys_compare — Cyphys against other physics engines

`cyphys_compare` runs the same scenes on Cyphys and on other engines and prints, for each scene, the
step times next to quality measurements computed by the harness itself: a fast engine that sinks,
explodes, tunnels or drifts shows it in the same row.

Engines built today: **Cyphys** (this checkout) and **Jolt Physics** (fetched at a fixed tag,
`v5.7.0` by default). The scenes are plain data (`src/Scene.h`) and can be exported as JSON, so
harnesses that cannot link this one (Chaos inside an Unreal program, Box3D) can rebuild exactly the
same bodies, joints and rays.

This is a separate CMake project: it never changes how the Cyphys library is built or installed.

## Build

Requirements: those of Cyphys (MSVC 2022 or a C++20 compiler, CMake 3.24, the sibling CySkalyr and
CySokl install prefixes) and network access on the first configure (Jolt is fetched with git).

```powershell
cd bench/compare
cmake --preset windows-x64
cmake --build --preset windows-x64
.\build\windows-x64\Release\cyphys_compare.exe --list
```

Presets: `windows-x64` (Jolt with f32 positions), `windows-x64-jolt-dp` (Jolt built with
`JPH_DOUBLE_PRECISION`, reported as `jolt-dp`, for the large-world scene) and `portable` (Ninja).
CMake options: `COMPARE_WITH_JOLT`, `COMPARE_JOLT_TAG`, `COMPARE_JOLT_DOUBLE_PRECISION`,
`COMPARE_JOLT_AVX2` (OFF builds Jolt for SSE4.2 only).

## Run

```powershell
# Everything, 1 and 8 threads, 3 runs each, results written as JSON and CSV
.\build\windows-x64\Release\cyphys_compare.exe --threads=1,8 --repeat=3 --high-priority --out=build/results/run

# A few scenes, Cyphys with 2 substeps against Jolt with 8 velocity steps
.\build\windows-x64\Release\cyphys_compare.exe --scenes=pyramid,ragdolls --set=cyphys.substeps=2 --set=jolt.velocitySteps=8

# Export the scenes for another harness
.\build\windows-x64\Release\cyphys_compare.exe --export-scenes=build/scenes
```

`--help` lists every option. On a CPU with several core complexes (Ryzen 7900X: logical CPUs 0-11
are the first CCD), `--affinity=0xFFF` keeps every thread on one CCD so cross-CCD latency does not
blur the thread-scaling numbers.

Engine options (`--set=engine.key=value`):

| Engine | Keys |
| --- | --- |
| `cyphys` | `substeps`, `velocityIterations`, `relaxationIterations`, `contactHertz`, `allowedPenetration`, `parallelIslandMinConstraints`, `jointHertz`, `sleep`, `simd` (`auto`, `scalar`, `sse2`, `avx2`, `avx512`) |
| `jolt` | `velocitySteps`, `positionSteps`, `collisionSteps`, `sleep` |

### Cyphys phases (`--profile`)

The `windows-x64-profile` preset builds Cyphys with its CyInsightLib scopes (`CYPHYS_TRACE=ON`,
CMake option `COMPARE_TRACE`). With `--profile`, the first run of each Cyphys scene also prints its
time per phase (broad phase, narrow phase, islands, solver…) in ms per frame, for the thread that
calls `step()` and summed over every thread. Scope times are inclusive; tracing adds a little
overhead, so use the plain build for the timing columns.

```powershell
cmake --preset windows-x64-profile
cmake --build --preset windows-x64-profile
.\build\windows-x64-profile\Release\cyphys_compare.exe --scenes=pyramid --engines=cyphys --threads=8 --frames=200 --profile
```

`docs/PerformanceVsJolt.md` at the root of the repository uses these measurements.

## Scenes

| Scene | Content | Main measurements |
| --- | --- | --- |
| `pile_1k`, `pile_10k` | Boxes, spheres and capsules dropped as a block on a ground | Throughput, penetration, resting |
| `pyramid` | Square pyramid of 1,496 boxes of 1 m (kept awake) | Stacking: top drift, boxes moved |
| `many_pyramids` | 36 pyramids of 91 boxes (kept awake) | Independent islands, thread scaling |
| `joint_grid` | Net of 3,600 spheres and 7,080 point joints held by one edge, swinging down (kept awake) | Joint solver, joint error |
| `ragdolls` | 128 ragdolls of 11 bodies and 10 joints falling in a pile | Cone-twist and hinge limits, mixed shapes |
| `convex_vs_mesh` | 2,000 convex hulls on a 20,000-triangle terrain | Convex against mesh, bodies falling through |
| `raycast` | 100,000 closest-hit rays against a terrain and 1,000 boxes | Rays per second; hits and distance sum must match across engines |
| `ccd_bullets` | 400 spheres of 5 cm at 500 m/s against a wall 2 cm thick | Tunnelling with CCD on |
| `far_pyramid` | Pyramid of 385 boxes 10,000 km from the origin (`--far`, cm) | Large-world precision: compare with `jolt-dp` |

`--scale` multiplies the body counts of the scaled scenes; `--frames` overrides the frame counts
(600 frames of 1/60 s by default).

## What is measured

Times (ms): `total` is the sum of every `step()`; `med`, `p95` and `max` are per-frame statistics
after the first `--warmup` frames. Each (engine, scene, threads) runs `--repeat` times and the run
with the median total is reported (the JSON also keeps every run and the best total). `setup` is
the time to build the scene, `mem` the growth of the process's private bytes while it is built and
run (it includes memory an engine preallocates: Jolt's temporary allocator is 128 MB or more).

Quality (computed from the body states every engine reports, sampled every `--sample-every` frames
outside the timings, worst sample kept):

- `pen max`: depth of the lowest point of a body below the ground or terrain under it (cm). For
  hulls on the terrain this is the vertical depth of the lowest vertex, an estimate.
- `fell`: bodies whose centre ended below the ground or terrain.
- `jnt mean` / `jnt max`: distance between a joint's anchor points on its two bodies (cm).
- `drift`: displacement of the top box of a pyramid (cm); `moved`: boxes farther than 25 cm from
  their start.
- `tunnel`: bullets past the wall. `v mean`, `asleep`: mean speed (cm/s) and sleeping bodies at the end.
- `NaN`: bodies with a non-finite state.
- `det`: every repeat ended in the same state (hash of all body states); `xthr`: so did every
  thread count of that engine.
- `vs cyp`: time divided by Cyphys' time for the same scene and thread count.

## Fairness rules and known differences

- **Same scene, same physical properties.** Masses (density 1000 kg/m³), friction 0.6, restitution
  0, damping 0.05, gravity 9.81 m/s² come from the scene. Solver settings are each engine's
  defaults unless `--set` changes them; the report prints the settings in effect. The solvers
  differ (Cyphys: TGS Soft with substeps; Jolt: sequential impulses with velocity and position
  steps), so iteration counts are not comparable: compare quality columns before times.
- **Units.** Scenes are in Cyngine's units (cm, +Z up). The Jolt backend scales lengths by 0.01
  (metres) and keeps the axes; its capsules lie along local Y, so a capsule body gets a fixed
  rotation that is removed again when its state is read.
- **Threads.** `--threads=N` means N threads doing the work, the calling thread included
  (Cyphys `WorkStealingJobSystem(N)`, Jolt `JobSystemThreadPool` with N - 1 workers).
- **Build flags.** Cyphys builds as it ships: no contraction and no fast-math in both modes (`/fp:strict`
  with MSVC, `-fno-fast-math -ffp-contract=off` with clang-cl), SSE2 code with AVX2 / AVX-512 kernels
  chosen at run time, no LTO. The presets `windows-x64-clang` and `windows-x64-clang-fast` build both
  engines with clang-cl 23.1.7 (Cyngine's toolchain); the second runs Cyphys' hot paths on
  `cyskalyr::fast` (`CYPHYS_DETERMINISTIC=OFF`). Jolt builds as its CMake does by
  default: `/fp:fast`, AVX2/FMA, LTO, and without the profiler, debug renderer and floating-point
  exception checks (what its `Distribution` configuration leaves out).
- **Sleeping** is on, except in the stacking and joint scenes, whose bodies are kept awake so the
  solver is measured rather than sleeping bodies.
- **Joints** are given in world space (anchor, twist or hinge axis, normal). Limits are symmetric
  because the engines may measure hinge and twist angles with opposite signs. Bodies of a ragdoll
  do not collide with the body they are jointed to (Cyphys: `collideConnected = false`; Jolt: a
  `GroupFilterTable` per ragdoll).
- **Rays** start outside every shape (engines answer a ray starting inside a solid differently);
  identical `hits` and `dist sum` across engines show that both built the same scene.

## Next steps

- A Chaos runner in the Unreal fork's `HeadlessChaosPerf` program that reads the exported JSON and
  writes the same CSV columns (stock Chaos and the CyAtlas variant measured separately).
- A Box3D backend at a pinned commit.
- An "equal quality" mode: tune each engine's iterations until the pyramid drift and joint error
  match, then compare times.
- An HTML report built from the JSON results.
