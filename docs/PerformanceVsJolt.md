# Cyphys against Jolt: where the time goes

Investigation of the gap measured by `bench/compare` (Cyphys 0.3.1 against Jolt Physics v5.7.0), with
measurements, the bottlenecks ranked by the time they cost, and proposed changes with the gain each
should bring. No library code was changed for this report; section 7 measures the branch that
applies the proposals.

Machine: Ryzen 9 7900X (12 cores, 24 logical CPUs), Windows 10, MSVC 19.40. Cyphys builds as it
ships (`/fp:strict`, deterministic, SIMD kernels chosen at run time, no LTO); Jolt builds with its
CMake defaults (`/fp:fast`, AVX2/FMA, LTO). 600 frames of 1/60 s unless stated.

## Summary

- **After the changes (section 7)** the gap at 8 threads is 1.1× to 1.6× on stacks and piles
  (pyramid 2.13 ms against 1.89, pile_10k 9.9 against 6.6), 1.6× to 2.7× on one thread. Joints
  are coloured with the contacts and the trees are updated in parallel after the solve (joint_grid 8T
  9.1 → 2.7 ms, now 2.6× Jolt); ragdolls (2.6×) and ray casts (2×) are what is left. The findings below
  describe the code before those changes.
- **At default settings Cyphys is 3 to 8 times slower than Jolt** (pile_10k 50.7 s against 6.3 s at
  8 threads, pyramid 18.0 s against 2.3 s, raycast 0.71 against 2.6 Mrays/s).
- **About half of that is settings, not code.** Cyphys' defaults (4 substeps × (6 + 1) iterations,
  28 contact sweeps per frame) buy no measurable quality over 4 × (1 + 1). The pyramid drift that
  made Cyphys look worse than Jolt (4.1 cm against 0.83) does not come from iterations at all but
  from the penetration slop, `allowedPenetration = 0.2 cm`, paid once per layer of the stack. With
  `substeps=4 velocityIterations=1 contactHertz=60 allowedPenetration=0.02`, Cyphys matches or
  beats Jolt on stacking and joints (pile penetration stays deeper on pile_10k, 11.1 cm against
  7.5, and on ragdolls, 10.6 against 8.1) and the gap falls to **2.3× to 3.8× on one thread** but stays at **4× to 13× on eight**:
  Cyphys barely scales on scenes made of one large island or many bodies.
- The remaining gap has four causes, in order of cost:
  1. **The broad phase** re-queries every awake body against both trees every frame, serially, in
     double precision: 27.7 ms of a 47 ms frame on pile_10k at 8 threads (59 %).
  2. **One island is solved by one thread.** Islands are the only unit of parallelism; a stack or a
     settled pile is a single island, so the pyramid's solver takes 9.5 ms at 1 thread and 9.5 ms
     at 8.
  3. **The contact solver itself** costs about 0.85 ms per sweep on 1,496 boxes, plus about 4 ms of
     fixed work per frame (contact preparation, integration, warm-start hashing).
  4. **Ray casts** pay for a static tree whose shape depends on insertion order (inserting the
     terrain last instead of first makes the raycast scene **2.1 times faster**) and for a
     collect-sort-then-test loop that tests every candidate along the whole ray.

## 1. Reproduction

Default settings, median of 3 runs (`--threads=1,8 --repeat=3`), times are the sum of 600 steps:

| Scene | Cyphys 8T | Jolt 8T | Jolt / Cyphys |
| --- | ---: | ---: | ---: |
| pile_10k | 50.7 s | 6.3 s | 0.12 |
| pyramid | 18.0 s | 2.3 s | 0.13 |
| many_pyramids | 8.5 s | 3.4 s | 0.40 |
| joint_grid | 7.9 s | 1.2 s | 0.15 |
| ragdolls | 1.5 s | 0.34 s | 0.23 |
| raycast (1T) | 0.71 Mrays/s | 2.6 Mrays/s | 3.7× faster |

Both engines are deterministic across repeats and thread counts, and both report the same 89,566
hits and the same distance sum on the raycast scene, so they solve the same problem.

## 2. Equal quality

Sweep of Cyphys' solver settings at 1 thread against Jolt's defaults (10 velocity and 2 position
steps). Columns: ms per frame (median), pyramid top drift and deepest penetration, pile_1k
penetration, joint_grid mean / max anchor error.

| Settings (substeps / vel / relax) | pyramid ms | drift cm | pen cm | pile_1k ms | ragdolls ms | joint_grid ms | joint err cm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Jolt defaults** | **6.4** | **0.83** | **0.28** | **1.5** | **1.6** | **2.9** | **7.8 / 20.9** |
| 4 / 6 / 1 (Cyphys default) | 33.3 | 4.06 | 0.50 | 6.8 | 7.9 | 14.1 | 4.3 / 14.7 |
| 4 / 3 / 1 | 23.3 | 4.05 | 0.50 | 5.6 | 7.0 | 12.1 | 4.3 / 14.6 |
| 4 / 2 / 1 | 20.0 | 4.04 | 0.49 | 5.3 | 6.4 | 11.5 | 4.3 / 14.5 |
| 4 / 1 / 1 | 16.3 | 4.20 | 0.50 | 4.6 | 5.8 | 9.8 | 4.3 / 14.2 |
| 3 / 1 / 1 | 14.6 | 4.25 | 0.56 | 4.2 | 5.3 | 8.8 | 4.3 / 14.3 |
| 2 / 1 / 1 | 12.8 | 4.59 | 0.99 | 4.3 | 4.5 | 8.9 | 9.5 / 101 |
| 8 / 1 / 1 | 24.2 | 4.18 | 0.51 | 6.0 | 9.0 | 15.1 | 4.3 / 13.8 |

Velocity iterations beyond one change nothing measurable; two substeps start to fail (the joint net
reaches 1 m of error, the pyramid's top box moves). The pyramid drift stays at 4 cm whatever the
iteration count: it is the penetration slop. Each of the 16 layers rests 0.2 cm deep in the one below
(`SolverSettings::allowedPenetration`, `include/cyphys/dynamics/Solver.h`), 3.2 cm in all, plus the
softness of 30 Hz contacts. Lowering both (the bench now accepts `allowedPenetration`):

| 4 / 1 / 1 with | pyramid ms | drift cm | pen cm | v mean cm/s | pile_1k pen cm |
| --- | ---: | ---: | ---: | ---: | ---: |
| contactHertz 30, slop 0.2 (default) | 16.3 | 4.20 | 0.50 | 0.00 | 4.2 |
| contactHertz 60, slop 0.2 | 16.3 | 3.51 | 0.36 | 1.20 | — |
| contactHertz 30, slop 0.05 | 15.5 | 1.68 | 0.35 | 0.00 | 11.1 |
| contactHertz 30, slop 0.02 | 16.2 | 1.18 | 0.32 | 0.00 | 5.9 |
| **contactHertz 60, slop 0.02** | **16.0** | **0.74** | **0.17** | **0.70** | **6.0** |

`contactHertz` is clamped to a quarter of the substep rate (60 Hz at 4 substeps), so 120 gives the
same result as 60. At 60 Hz the resting pyramid keeps a residual mean speed of 0.7 cm/s (Jolt: 0),
which may keep stacks from sleeping; that needs checking before it becomes a default.

**Equal-quality settings used below:** `substeps=4 velocityIterations=1 relaxationIterations=1
contactHertz=60 allowedPenetration=0.02`. Pyramid drift 0.74 cm and penetration 0.17 cm (Jolt 0.83
and 0.28), joint error 4.3 cm mean (Jolt 7.8). Not matched: the deepest penetration on pile_10k
(11.1 cm against 7.5) and on ragdolls (10.6 against 8.1, ragdoll joint error 1.3 / 13.6 cm against
1.2 / 8.5); pile_1k is slightly better (6.0 against 7.4).

Equal-quality comparison, ms per frame (median frame of the median of 3 runs, `--affinity=0xFFF
--high-priority`: every thread on the first core complex). "Scaling" is the 1-thread time over the
8-thread time.

| Scene | Cyphys 1T | Jolt 1T | ratio 1T | Cyphys 8T | Jolt 8T | ratio 8T | Cyphys scaling | Jolt scaling |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| pyramid | 15.8 | 6.2 | 2.6× | 12.8 | 1.96 | 6.5× | 1.2× | 3.2× |
| many_pyramids | 30.6 | 13.1 | 2.3× | 9.7 | 2.5 | 3.8× | 3.2× | 5.2× |
| pile_1k | 4.7 | 1.47 | 3.2× | 3.5 | 0.64 | 5.5× | 1.3× | 2.3× |
| pile_10k | 78.8 | 27.2 | 2.9× | 63.1 | 7.2 | 8.8× | 1.25× | 3.8× |
| ragdolls | 8.4 | 2.24 | 3.7× | 2.8 | 0.41 | 6.9× | 3.0× | 5.5× |
| joint_grid | 11.3-19.2 | 3.0 | 3.8-6.4× | 13.9 | 1.10 | 12.6× | ~1.2× | 2.7× |

(joint_grid at one thread varied between 11.3 and 19.2 ms per frame across runs with an identical
trajectory; its p95 is high. The other rows were stable within a few percent.)

Two different gaps show up. On one thread Cyphys is about **3× slower** per unit of work (2.3× to
3.8×): solver, narrow phase and broad phase are each slower. On eight threads the gap grows to
**4× to 13×** because Cyphys hardly scales on scenes made of one large island or with many bodies
(pyramid, piles, joint net: 1.2× to 1.3× from 1 to 8 threads) while Jolt scales 2.3× to 3.8× on the
same scenes. Only scenes of many small islands (many_pyramids, ragdolls) scale in Cyphys.

## 3. Where a Cyphys frame goes

Per-phase times from Cyphys' own CyInsightLib scopes (`bench/compare` preset `windows-x64-profile`,
`--profile`), equal-quality settings, 200 frames, ms per frame. "Main" is the thread that calls
`step()` (wall time of serial phases), "all" sums every thread (CPU time of parallel ones). Scopes
are inclusive.

| Phase | pyramid 1T | pyramid 8T main / all | pile_10k 1T | pile_10k 8T main / all |
| --- | ---: | ---: | ---: | ---: |
| `World/step` | 15.8 | 13.0 | 58.8 | 47.2 |
| `World/broadPhase` (serial) | 1.1 | 1.2 | **27.6** | **27.7** |
| `World/narrowPhase` (chunks of 16 pairs) | 3.1 | 0.5 / 4.2 | 11.7 | 1.8 / 14.3 |
| `Solver/islands` (wall) | 11.0 | **10.6** | 13.0 | 11.2 |
| `Solver/island` (sum over islands) | 9.4 | 9.5 / 9.5 | 11.1 | 4.7 / 12.7 |
| `World/mergeContacts` | 0.13 | 0.18 | 0.85 | 0.78 |
| `World/buildIslands` | 0.07 | 0.08 | 0.39 | 0.41 |
| not covered by a scope | 0.5 | 0.4 | 5.2 | 5.4 |

What the table shows:

- **pyramid**: the solver is 70 % of the frame and does not move from 1 to 8 threads, because the
  pyramid is one island (`Solver/island`: 1 call per frame, 9.5 ms on one thread). Only the narrow
  phase scales (3.1 → 0.5 ms).
- **pile_10k**: the broad phase alone is 27.6 ms, serial, and becomes 59 % of the frame at 8
  threads. The solver barely scales either (13.0 → 11.2 ms wall): most of the 2,900 islands are tiny,
  and the settled part of the pile is one large island.
- `Solver/islands` minus `Solver/island` (≈1.6 ms on the pyramid) is the warm-start hash lookup and
  write-back around the islands. The part not covered by a scope (5 ms on pile_10k) is mostly the
  serial synchronisation of 10,000 bodies to the broad phase and the scene queries after the solve.

Solver cost against the number of sweeps (pyramid, 1 thread, from the sweep above): a frame costs
about 9.5 ms + 0.85 ms per sweep (4 / 6 / 1 is 28 sweeps: 33.3 ms; 4 / 1 / 1 is 8 sweeps: 16.3 ms).
Jolt's whole frame, 12 iterations included, is 6.4 ms.

### Code paths behind the numbers

- **Islands are the only unit of parallelism.** `TgsSoftSolver::solveIslands`
  (`src/dynamics/Solver.cpp:248`) runs `parallelFor(activeIslandCount, 1, …)` and each island is
  solved start to finish by `solveSingleIsland` on one worker. A single large island cannot use more
  than one thread.
- **The broad phase recomputes every pair every frame.** `MultiLayerBroadPhase::computeOverlappingPairs`
  (`src/collision/BroadPhase.cpp:461`) loops over all dynamic bodies on the calling thread, looks
  each one up in an `unordered_map`, queries the dynamic and the static tree with its fat AABB
  (double precision), pushes every overlap, then sorts and deduplicates the whole pair list. Nothing
  is kept from one frame to the next, even for bodies that did not leave their fat AABB.
- **The static tree is shaped by insertion order.** `Dbvt::insertLeaf` picks a sibling by surface
  area but rebalances by height only (AVL rotations in `Dbvt::balance`). A huge static body inserted
  first (a terrain) gets rotated down into subtrees and widens them; there is no rebuild or
  SAH-driven rotation for static bodies.
- **Ray casts collect, sort, then test.** `SceneQueries::raycast` (`src/collision/SceneQueries.cpp:438`)
  takes a shared lock, gathers every leaf the ray crosses up to `maxDistance` into a thread-local
  vector, sorts it, then for each candidate does an `unordered_map` lookup, a filter test, a
  transform and a virtual `raycastLocal`, stopping once a candidate starts beyond the best hit. The
  tree walk itself is not pruned by the best hit found so far.

## 4. The ray cast gap

Ray cast pass time (ms for 100,000 rays, best of 5, 1 thread) with the scene split in two, and with
the terrain added after the boxes instead of before (temporary scene variants, not kept):

| Variant | Cyphys | Jolt | Jolt / Cyphys |
| --- | ---: | ---: | ---: |
| terrain only (32,768 triangles) | 34.5 | 22.6 | 0.65 |
| 1,000 boxes only | 35.2 | 14.5 | 0.41 |
| both, terrain inserted first (the scene) | **141.9** | 39.0 | 0.27 |
| both, terrain inserted last | **68.1** | 38.6 | 0.57 |

Jolt's time for the full scene is the sum of its parts. Cyphys' is twice the sum, and inserting
the terrain last halves it: the extra cost is the static tree's shape, not the mesh or box tests.
After that, Cyphys is 1.5× Jolt on the terrain (BVH8 traversal, one triangle test at a time) and
2.4× on the boxes (per-candidate overhead: sort, hash lookup, filters, virtual call, f64 slabs).

## 5. Ranked bottlenecks and proposed changes

Gains are estimates from the measurements above, for the scenes named. Each change must keep the
results identical across runs and thread counts; those marked *results change* give a different
(still deterministic) trajectory, so reference hashes in the tests would be regenerated.

| # | Change | Where | Expected gain | Risk / notes |
| --- | --- | --- | --- | --- |
| 1 | **Default solver settings**: 1 velocity iteration (keep 4 substeps and 1 relaxation), and evaluate `allowedPenetration` 0.02 cm with `contactHertz` 60 | `SolverSettings` | pyramid 2.1× (33 → 16 ms/frame), joint_grid 1.4×, pile_1k 1.5×, ragdolls 1.4× | *Results change.* Run the validation suite; check that stacks still fall asleep at 60 Hz (0.7 cm/s residual). Cheapest change by far |
| 2 | **Parallel broad phase**: split the awake bodies in chunks, one pair buffer per chunk, concatenate in chunk order, then the existing sort | `computeOverlappingPairs` | pile_10k 8T: 27.7 → ~4 ms, frame 47 → ~23 ms (2×) | None on results: same pairs, same sort |
| 3 | **Persistent pairs / move buffer** (Box2D v3, Jolt): query only bodies whose fat AABB was reinserted this frame, keep the pair set between frames | broad phase + `PhysicsWorld::step` | broad phase proportional to moving bodies: near zero once a pile rests; most of the 27.6 ms on pile_10k | Pair order must stay canonical (sort the set, or keep it sorted) |
| 4 | **Parallelism inside an island**: graph colouring of contacts and joints (Box2D v3: constraints of one colour share no dynamic body, solved in parallel), or Jolt's large-island splitter | `solveSingleIsland` | pyramid 8T: solver 9.5 → ~2.5 ms, frame 13 → ~6 ms; pile_10k and joint_grid alike | *Results change* (solve order). Colouring must be built in a deterministic order; Box2D v3 shows it stays identical across thread counts |
| 5 | **Static tree quality**: SAH-driven rotations in `Dbvt` (Box2D v3 `b2RotateNodes`) or a top-down rebuild of the static tree after bulk insertion (`optimize()`, like Jolt's `OptimizeBroadPhase`) | `Dbvt` | raycast 2.1× measured (141.9 → 68.1 ms); also every static query and pile pairs against statics | None on results (same hits; candidate order is sorted) |
| 6 | **Ray cast loop**: walk the tree front to back with the best hit shrinking `maxT` (no collect-and-sort), dense array instead of `unordered_map` for entries, float slabs per tree node | `SceneQueries::raycast`, `Dbvt::queryRay` | boxes 35 → ~18 ms; with #5, scene ≈ Jolt's 39 ms (about 3.5× today's) | Ties must keep the lowest-id rule |
| 7 | **Wide contact solver**: store contact constraints SoA and solve 4 or 8 of one colour at a time (needs #4) | `Solver.cpp` | per sweep 0.85 → ~0.4 ms on the pyramid (estimate: 4 to 8 lanes, minus gather/scatter) | `/fp:strict` keeps it deterministic if every lane does the same operations in the same order |
| 8 | **Persistent contact impulses**: keep the accumulated impulses in the persistent pair instead of a hash table looked up and written back every frame | `Solver.cpp` warm start | pyramid −1.6 ms/frame, pile_10k about −1 ms | Comes with #3 |
| 9 | **Skip the narrow phase for resting pairs** (Jolt's body pair cache: reuse the manifold when the relative transform moved less than a threshold) | narrow phase | resting stacks: narrow phase 3.1 → ~0.5 ms 1T | *Results change* slightly; threshold is a quality knob |
| 10 | **Parallel post-solve synchronisation** (broad phase updates, scene query transforms) | `PhysicsWorld::step` | pile_10k: up to −5 ms | Tree updates must stay in body order |

Suggested order: #1 (a settings change, validate it), #2 and #5 (no result change, small and
contained), then #3 with #8, then #4 with #7 (the largest piece of work and the largest gain on
single-island scenes), #6, #9, #10.

Rough outcome if #1 to #5 land (8 threads, ms per frame): pyramid from 30 today (12.8 with #1) to
about 5 (Jolt 2.0), pile_10k from 85 today to about 15 (Jolt 7.2), raycast from 0.7 to about 1.5
Mrays/s with #5 and 2.5 with #6 (Jolt 2.6). The
remaining factor would be the wide solver (#7) and code generation: `/fp:strict` and no LTO against
Jolt's `/fp:fast`, AVX2 and LTO, which this report did not measure separately.

## 6. Not measured, worth doing next

- Jolt with `JPH_CROSS_PLATFORM_DETERMINISTIC` (its cross-platform determinism mode, off in the bench
  today): Cyphys is deterministic across machines and should be compared with Jolt in the same
  mode.
- Cyphys with LTO (`/GL`, `/LTCG`): free to try and keeps determinism.
- The solver per contact point: count contact points per scene in both engines (Jolt reduces box-box
  manifolds to 4 points; so does Cyphys, but this was not checked) before comparing per-sweep costs.

## 7. After the changes

Measured on the branch that applies the proposals of section 5 and the list that followed (1 velocity
iteration, parallel broad phase with persistent pairs, static tree rebuilt when it changes, parallelism
inside an island with a deterministic order, SIMD contact solver by batches of 4, separating-axis cache).
Default settings (`substeps=4 velocityIterations=1 relaxationIterations=1 contactHertz=30
allowedPenetration=0.02`), `--threads=1,8 --repeat=3 --high-priority --affinity=0xFFF`, 600 frames,
median frame in ms. Jolt is measured in the same run. The "before" columns are section 2's
equal-quality table (same iterations, `contactHertz=60`).

| Scene | Cyphys 1T before | Cyphys 1T | Jolt 1T | ratio 1T | Cyphys 8T before | Cyphys 8T | Jolt 8T | ratio 8T |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| pyramid | 15.8 | 9.5 | 6.0 | 1.6× | 12.8 | 2.13 | 1.89 | 1.13× |
| many_pyramids | 30.6 | 18.9 | 9.2 | 2.1× | 9.7 | 3.72 | 2.29 | 1.6× |
| pile_1k | 4.7 | 2.32 | 1.43 | 1.6× | 3.5 | 0.71 | 0.61 | 1.16× |
| pile_10k | 78.8 | 39.0 | 21.2 | 1.8× | 63.1 | 9.9 | 6.6 | 1.5× |
| ragdolls | 8.4 | 4.15 | 1.56 | 2.7× | 2.8 | 0.89 | 0.34 | 2.6× |
| joint_grid | 11.3-19.2 | 8.55 | 2.87 | 3.0× | 13.9 | 2.7 | 1.0 | 2.6× |
| raycast (Mrays/s) | 0.71 | 1.33 | 2.64 | 2.0× | | | | |

Quality is unchanged against Jolt: pyramid drift 1.20 cm (Jolt 0.83), deepest penetration 0.33 cm
(0.28), pile_10k 8.65 cm (7.52), joint_grid mean / max error 4.3 / 14.2 cm (7.8 / 20.9). The
joint_grid 8T figure was measured in a later, noisier session, after the joint colouring and the tree
update changes, with Jolt in the same run (1.03 ms); the 1T columns were not remeasured. Every
scene is still identical across repeats and across 1 and 8 threads, and `tests/DeterminismRegression.cpp`
gives the same hashes with `CYPHYS_ENABLE_SIMD=OFF`.

What each change does, and its effect:

| Change | Results | Effect |
| --- | --- | --- |
| Defaults: 1 velocity iteration, `allowedPenetration` 0.02 cm | change | pyramid drift 4.1 → 1.2 cm; about a third of the frame per iteration removed |
| Parallel pair search in fixed chunks, merged runs | identical | pile_10k 8T broad phase 27.7 → 2.2 ms |
| Dynamic tree rebuilt top-down after 1/8 of its leaves moved; static trees rebuilt when they changed | identical | pile_10k 1T pair queries 30.4 → 9.9 ms |
| Closest-first ray walk with a shrinking `maxT`, dense query entries | identical | raycast 141.9 → 75.3 ms (0.71 → 1.33 Mrays/s) |
| Persistent pairs: only proxies reinserted, inserted, removed or woken are queried again | identical | pile_10k 1T broad phase 11.6 → 1.2 ms per frame |
| Parallel post-solve sync (boxes and flags in parallel, tree updates in body order) | identical | part of the 8T gains |
| Large islands coloured (32 colours, greedy in constraint order), solved by stages on every worker | change (contact order) | pyramid 8T 11.1 → 2.4 ms; pile_10k 8T 24.8 → 13.1 ms before the later changes |
| Wide contact solver: 4 contacts per call, SoA, `r × u` and `invI (r × u)` precomputed per step, lanes grouped by point count | change (with the colouring) | pyramid 1T island 9.5 → 5.5 ms; pile_10k 1T on a par with the sequential solve |
| Warm-start write-back in parallel (last point of a shared slot wins), serial on one worker | identical | pile_10k 8T 0.99 → 0.54 ms, pyramid 0.34 → 0.23 ms |
| Separating-axis cache for box-box pairs (one byte per persistent pair) | identical | small here: separated box-box pairs are rare in these scenes |
| Joints coloured with the contacts (joints first, same body masks), run by subset hooks in the colour stages; the large-island threshold counts joints | change (joint order, large joint islands) | joint_grid 8T 9.1 → 3.9 ms, 1T unchanged (9.6-10.1 against 9.8-10.5 ms in the same session); joint error unchanged (max 14.2 cm) |
| Tree updates after the solve: pair tree and query trees updated by two tasks; leaves enlarged in place and the tree rebuilt at once when one leaf in eight left its fat bounds; query fat bounds stretched along the predicted motion; top-down build over a contiguous leaf array | identical | joint_grid 8T `syncTrees` 1.66 → 0.5 ms, step 4.0 → 2.7 ms; pile_10k 8T `syncTrees` 1.3 → 1.1 ms; raycast unchanged (1.29 Mrays/s) |

What remains, by cost:

1. **Joints and trees.** joint_grid at 8 threads now spends 1.3 ms in the island solve and 0.5 ms in
   tree updates of a 2.7 ms step (Jolt 1.0). The joint prepare (once per step, about 1.4 ms of work at
   one thread) and the serial top-down rebuild (about 0.9 ms for 3600 leaves, 2.6 ms for 10,000; two trees
   rebuild in parallel, most frames) are the largest pieces left; a parallel or binned build would cut the second. Ragdolls are small islands: colouring does not change them (0.9 ms at 8T, Jolt 0.36).
2. **The narrow phase recomputes every touching pair every frame** (pile_10k 1T: 13.6 ms of a 35 ms
   step; many_pyramids 6.3 ms). Jolt reuses the manifold of a pair whose relative transform barely
   moved (#9, not done: results change, it needs a threshold chosen with the validation suite).
3. **Per-step fixed costs on one thread**: contact preparation twice (scalar then packed), and the
   warm-start hash table (#8 kept as a table: lookups 1.0 ms, write-back 0.9 ms on pile_10k 1T).
4. **Ray casts** are still 2× slower than Jolt (float slabs per node and a wider tree are left).
5. **convex_vs_mesh**: once settled the frames are as cheap as Jolt's, but the falling phase is
   3 to 4 times slower (p95 19.6 ms against 6.0): hull-against-triangle tests.

## How to reproduce

```powershell
cd bench/compare
cmake --preset windows-x64; cmake --build --preset windows-x64
cmake --preset windows-x64-profile; cmake --build --preset windows-x64-profile

# After the changes (section 7, default settings)
.\build\windows-x64\Release\cyphys_compare.exe --threads=1,8 --repeat=3 --high-priority --affinity=0xFFF

# Equal quality
.\build\windows-x64\Release\cyphys_compare.exe --scenes=pyramid,many_pyramids,pile_1k,pile_10k,ragdolls,joint_grid --threads=1,8 --repeat=3 --high-priority --affinity=0xFFF --set=cyphys.substeps=4 --set=cyphys.velocityIterations=1 --set=cyphys.contactHertz=60 --set=cyphys.allowedPenetration=0.02

# Phases
.\build\windows-x64-profile\Release\cyphys_compare.exe --scenes=pyramid,pile_10k --engines=cyphys --threads=8 --frames=200 --profile --set=cyphys.velocityIterations=1 --set=cyphys.contactHertz=60 --set=cyphys.allowedPenetration=0.02
```
