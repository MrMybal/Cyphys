# Cyphys Architecture

## Layered Target Boundaries

| CMake Target | Responsibility | Dependencies |
| --- | --- | --- |
| `Cyphys::Runtime` | SoA rigid bodies, lock-free `ReadSnapshot`, `WorkStealingJobSystem`, LWC double DBVT broad-phase, analytical + GJK/EPA + SAT narrow-phase, TGS Soft solver, CCD TOI cast, Joints, `LocalPhysicsGrid`, Character/Ragdoll/Vehicle/XPBD/Destruction. | C++20 STL only |
| `Cyphys::Cook` | Deterministic 3D Quickhull + convex decomposition + Mirtich exact inertia (`ConvexCooker`), SAH BVH2 → BVH4/BVH8 + active-edge flagging (`BvhCooker`), portable `.cyphys` codec (`BinaryCodec`). | `Cyphys::Runtime` |
| `Cyphys::CyprismeBridge` *(opt-in)* | Extracts collision/visibility geometry from `CyprismeAsset`, cooks Cyphys shapes, reads/writes `.cyphys` blobs in `.cyprisme` `UserChunks` (`CPHS`/`CPHC`/`CPHV`). | `Cyphys::Cook`, `Cyprisme::Runtime` |
| `Cyphys::Cyphys` | Umbrella interface target combining `Runtime` + `Cook`. | — |
| `cyphys_cli` *(opt-in)* | CLI tool: `cook`, `inspect`, `bench`, `verify-determinism`. | `Cyphys::Cyphys` |

## Frame Pipeline (`PhysicsWorld::step(dt)`)

1. Reset `FrameAllocator`.
2. Run `CcdSystem::resolveFastBodies` (TOI shape casts for fast `ccdEnabled` bodies).
3. Refresh the DBVT proxies (`cyskalyr::DAabb`) of the CCD bodies, and those of the fast kinematic bodies with where the step takes them.
4. Compute deterministically sorted overlapping pairs (`MultiLayerBroadPhase`).
5. Parallel narrow-phase (`IJobSystem::parallelFor`) into fixed-size per-chunk buffers, concatenated in pair order (deterministic for any thread count, no sort). Pairs excluded with `addCollisionExclusion` (e.g. joints with `collideConnected = false`) are skipped.
6. Build deterministic disjoint islands (`IslandBuilder` union-find with canonical min-index roots; each island has a world origin, `Island::origin`).
7. Parallel TGS Soft island solve (`TgsSoftSolver::solveIslands`) with substepping, warm-starting, contacts, and `JointManager` hooks; then move the kinematic bodies.
8. Sync moved dynamic bodies back to broad-phase and `SceneQueries`.
9. Dispatch `IContactListener` events (`onContactAdded` / `Persisted` / `Removed`).
10. Publish the lock-free triple-buffered `ReadSnapshot` for `Cyveyl` (once per step; `createBody` does not publish).
