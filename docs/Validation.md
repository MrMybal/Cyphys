# Validation & Benchmarking

## Automated Test Suites

Run all suites via `python scripts/validate.py` or `ctest`:

1. `cyphys_contracts` — Handle ABI, CPU detection/dispatch, `Hasher64` `-0.0` canonicalization, 64B `FrameAllocator`, `WorkStealingJobSystem` stress test.
2. `cyphys_math_lwc_regression` — Zero NaN guards, quaternions/swing-twist, inertia tensors, LWC precision at `10^8` km, bit-exact SIMD (`SSE2`/`AVX2`/`AVX-512`/`NEON`) vs `Scalar`.
3. `cyphys_queries_visibility_regression` — Quickhull exact volume/inertia, BVH4/BVH8 SIMD vs brute-force parity, anti-ghost active edges, `.cyphys` round-trip & corruption check, Simple/Complex/Visibility + AlphaTest UV0, ShapeCast, Overlap, HeightField.
4. `cyphys_collision_regression` — All 25 convex pair combinations, smooth sliding across multi-triangle mesh seams (zero ghost bounce), HeightField collision.
5. `cyphys_stability_regression` — 20-box stack stability & sleeping, 1:100 mass ratio, lock-free `ReadSnapshot`.
6. `cyphys_determinism_regression` — Bit-exact `stateHash64` across 1T, 4T, and 8T over 1000 frames (and SIMD vs Scalar via `scripts/verify_simd.py`).
7. `cyphys_jalon3_regression` — 500 m/s CCD zero-tunneling, 20-link chain, motorized hinge, breakable joint, `LocalPhysicsGrid` at 20,000 m/s at `10^8` km + seamless transfer.
8. `cyphys_systems_regression` — CharacterController (steps, moving platforms, dynamic push), Ragdoll (pose drive + limp fall), Vehicle (suspension, tires, gears, anti-roll), XPBD Cloth, Destruction fracture graph.
9. `cyphys_cyprisme_bridge_regression` *(when `CYPHYS_BUILD_CYPRISME_BRIDGE=ON`)* — End-to-end `CyprismeAsset` → `Cyphys` cooking, `UserChunks` round-trip with zero render-page decode, `RenderOnly` filtering, Visibility AlphaTest UV0, and rigid-body collision.
10. `cyphys_scenario_regression` — Ordinary game scenes against what the textbook or common sense says: slopes, drums, doors, piles, kerbs, lifts, turntables, cars, cloth, characters, limp ragdolls. An argument plays only the scenes whose name contains it.
11. `cyphys_query_regression` — Long shots, sweeps and overlaps over large meshes, terrains with holes and compounds of many children, against the same world made of single shapes.
12. `cyphys_saved_state_regression` — Roll back and replay with every system, to the last bit, in the same world or in others with more threads; refusal of damaged states and of invalid time steps.
13. `cyphys_audit_*_regression`, `cyphys_contact_manifold_regression`, `cyphys_frame_*`, `cyphys_skeletal_convex_regression`, `cyphys_softbody_deformable_regression` — One test per defect found by the audits, contact manifolds case by case, units and frame.
14. `cyphys_zero_alloc_audit` — No heap allocation in a step once warmed up.

## Benchmarks (`cyphys_measurements`)

Enable with `-DCYPHYS_BUILD_MEASUREMENTS=ON` to measure:
- BVH4 / BVH8 raycast throughput across `Scalar`, `SSE2`, `AVX2`, and `AVX-512`.
- Multi-core scaling (`1 → 8` threads) with bit-exact hash confirmation.
- 10,000 rigid bodies scene throughput and SoA memory per body.

## Cross-engine comparison (`bench/compare`)

`bench/compare` is a separate CMake project that runs the same scenes on Cyphys and on Jolt Physics
(fetched at a fixed tag) and reports step times next to quality measurements computed by the
harness (penetration, joint error, pyramid drift, tunnelling, determinism across repeats and
thread counts). Scenes can be exported as JSON for harnesses that cannot link it (Chaos, Box3D).
See [bench/compare/README.md](../bench/compare/README.md).
