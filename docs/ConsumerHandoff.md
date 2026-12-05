# Cyphys Consumer Handoff (`Cyngine`, `CyECS`, `Cyveyl`, `CyDSP`, `CyphysUE`)

Ready-to-consume CMake package reference for integrating **Cyphys v0.4.0** into **Cyngine**, **CyECS**, **Cyveyl**, **CyDSP**, and a future Unreal Engine plugin (**CyphysUE**).

---

## 0. Frame and Units

Cyphys works in Cyngine's frame and unit, the convention of CySkalyr and of every Cyngine library. Nothing is converted at the boundary with Cyprisme or another Cyngine library.

| Quantity | Unit |
| --- | --- |
| Axes | +X forward, +Y right, +Z up, left-handed (a positive turn about +Z takes +X to +Y) |
| Length, position | cm (1 unit = 1 cm) |
| Mass, time, angle | kg, s, rad |
| Velocity, acceleration | cm/s, cm/s² (default gravity: (0, 0, -981)) |
| Force | kg·cm/s² (1 N = 100) |
| Linear impulse | kg·cm/s (1 N·s = 100) |
| Torque | kg·cm²/s² (1 N·m = 10⁴) |
| Moment of inertia | kg·cm² (10⁴ times the value in kg·m²) |
| Density | kg/cm³ (water: 10⁻³; default 10⁻⁶ = 1 kg/m³) |
| Spring stiffness, damping | kg/s² (same number as N/m), kg/s (same number as N·s/m) |

Capsules and cylinders lie along their local Z axis. A height field is a grid in its local XY plane with heights along Z. The vehicle chassis frame is +X forward, +Y right, +Z up, and a positive steer angle turns right. The front face of a triangle is the side its normal `cross(b - a, c - a)` points to (outward for closed meshes, up for ground): its vertices turn clockwise seen from the front. `cyphys/core/Units.h` lists every derived unit.

### Maths types

The public API takes and returns CySkalyr's types, written in full: `cyskalyr::Vec3` (local positions,
directions, velocities, f32), `cyskalyr::DVec3` (world positions, f64), `cyskalyr::Quat`, `cyskalyr::Mat3`,
`cyskalyr::Mat4`, `cyskalyr::Aabb` (local bounds, `lower` / `upper`, empty box at +-infinity) and
`cyskalyr::DAabb` (world bounds). Poses are CySkalyr's rigid transforms (0.9, frame functions 0.10): a body, a query shape,
a ragdoll bone or an animation bone in the world is a `cyskalyr::WorldRigidTransform` (f64 translation,
f32 rotation); a local frame (joint frame, shape in a compound, anchor) is a `cyskalyr::RigidTransform`.
Their products do not renormalise the rotation; Cyphys renormalises where it stores a product.

Cyphys has no maths of its own in its API: `cyphys::Vec3`, `Vec3d`, `WorldPos`, `Quat`, `Mat3`, `Aabb3f`,
`Aabb3d`, `Transform`, `WorldTransform`, `IslandFrame`, `SectorCoord`, `cyphys::math::` and the
`cyphys/math/` headers are gone. An island or a soft body is relative to a world origin
(`Island::origin`, `XpbdSoftBody::origin()`, `cyskalyr::DVec3`); sectors are CySkalyr's `lwc/Sectors.h`.
`InertiaTensor` (`cyphys/dynamics/InertiaTensor.h`, kg.cm²) stays a Cyphys type.

Animation exchange (`SkeletalPhysicsInstance`) takes and returns bone poses as `WorldRigidTransform`. A
bone kept with a scale (`cyskalyr::Transform` in CyKine) goes through CySkalyr's functions, never a copy
written by hand: `WorldRigidTransform(rigidPart(transform))` one way, `pose.widened().toTransform()` the
other.

## 1. Installed Package Location & CMake Integration

- Set **`CMAKE_PREFIX_PATH`** to the prefix chosen when installing Cyphys (for example, `build/install` in your checkout).
- Install `Release` (`Cyphys*.lib`) and `Debug` (`Cyphys*d.lib`) separately when both MSVC `/MD` and `/MDd` consumers are needed.
- Cyphys' libraries are static. A consumer of a shared-CySkalyr build loads `cyskalyr` and `cysokl` from their own prefixes, never from Cyphys'.
- The installed tool of a shared-CySkalyr prefix (`bin/cyphys_cli`) finds them as follows:
  - **Linux**: through its run path, which points to the `lib/` folders of the CySkalyr and CySokl prefixes it was built against (no copy in Cyphys' prefix): those prefixes must stay where they are.
  - **Windows**: Windows has no run path, so copies of `cyskalyr.dll` and `cysokl.dll` sit next to `cyphys_cli.exe`. Never put this `bin/` folder on an application's `PATH`: Windows would load these copies, which are only refreshed when Cyphys is reinstalled, instead of the DLLs of the CySkalyr prefix the application is built against, and an older copy can break it.

```cmake
# Configure consumer with:
#   cmake -S . -B build -DCMAKE_PREFIX_PATH="/opt/cyphys;/opt/cyprisme"

find_package(Cyphys CONFIG REQUIRED)

# Standalone runtime (dedicated server, game runtime, CyECS physics system):
target_link_libraries(MyGameRuntime PRIVATE Cyphys::Runtime)

# Runtime + offline/runtime cooking & .cyphys binary codec:
target_link_libraries(MyEngineTarget PRIVATE Cyphys::Cyphys)

# Optional Cyprisme bridge (if Cyphys was installed with CYPHYS_BUILD_CYPRISME_BRIDGE=ON):
if(TARGET Cyphys::CyprismeBridge)
    target_link_libraries(MyAssetPipeline PRIVATE Cyphys::CyprismeBridge)
endif()
```

### Exported CMake Targets

| Target | Role | Links |
| --- | --- | --- |
| `Cyphys::Runtime` | Full 3D simulation, SoA `BodyStorage` + lock-free `ReadSnapshot`, `WorkStealingJobSystem`, LWC DBVT broad-phase, Narrow-Phase, TGS Soft solver, CCD, Joints, `LocalPhysicsGrid`, SceneQueries, Character, Ragdoll, Vehicle, XPBD SoftBody, Destruction. Zero external deps, zero graphics headers. | C++20 STL only |
| `Cyphys::Cook` | Deterministic 3D Quickhull, convex decomposition, SAH BVH4/BVH8 + active-edge cooker, `.cyphys` binary codec. | `Cyphys::Runtime` |
| `Cyphys::Cyphys` | Umbrella target combining `Runtime` + `Cook`. | — |
| `Cyphys::CyprismeBridge` *(opt-in)* | Extracts `extractCollisionSource` & `extractVisibilityGeometry` from `CyprismeAsset`, cooks Simple/Complex/Visibility shapes, reads/writes `.cyphys` blobs in `.cyprisme` `UserChunks` (`CPHS`/`CPHC`/`CPHV`). | `Cyphys::Cook`, `Cyprisme::Runtime` |

---

## 2. Integration Contracts by Subsystem

### A. `Cyveyl` (Renderer — Lock-Free Transform Snapshot & Debug Draw)

At the end of every `PhysicsWorld::step(dt)`, Cyphys publishes a lock-free **triple-buffered** snapshot. The physics thread never writes into the buffer the reader holds, so `Cyveyl` reads transforms without tearing and without stalling physics. Contract: a single consumer thread calls `readSnapshot()`; the returned view stays valid until that consumer calls `readSnapshot()` again. Bodies created since the last step appear in the next published snapshot.

A snapshot holds every body, but a step only rewrites the entries of the bodies that changed since its buffer was last written: those that could move, those of the islands solved and those changed through the `PhysicsWorld` API. The whole buffer is rewritten when more than a quarter of the bodies can move or changed, when a body was created or destroyed, and after a call to the non-const `PhysicsWorld::bodies()`, whose writes are not tracked (to read the body arrays, use the const overload: `std::as_const(world).bodies()`). A reference to the body arrays kept across steps must not be used to move a sleeping or static body: `setBodyTransform` does it, and updates the collision proxies too.

```cpp
#include <cyphys/world/PhysicsWorld.h>

cyphys::ReadSnapshotView snap = world.readSnapshot();
for (size_t i = 0; i < snap.count; ++i) {
    const cyphys::BodyTransformSnapshot& b = snap.data[i];
    // b.id (BodyId), b.position (cyskalyr::DVec3, cm), b.rotation (cyskalyr::Quat), b.linearVelocity, b.sleeping
}
```

For editor/debug visualization, implement `cyphys::IDebugRenderer` and pass it to `world.debugDraw(renderer)`.

### B. `CyECS` / `Cyngine` (Job System & World Ownership)

- Inject the engine thread pool by implementing `cyphys::IJobSystem` (`workerCount()`, `parallelFor(count, grainSize, fn)`) and setting `PhysicsWorldConfig::jobSystem`.
- Store `cyphys::BodyId` (8-byte generational handle) and `cyphys::ConstraintId` directly in ECS components.
- For spaceships / mobile interiors in LWC space (`> 10^8` km), attach a `cyphys::LocalPhysicsGrid` and use `transferBodyToWorld()` / `transferBodyFromWorld()` at airlock boundaries.

### C. `CyDSP` (Physical Impact Audio & Occlusion)

- Implement `cyphys::IContactListener` (`onContactAdded`, `onContactPersisted`, `onContactRemoved`) and register via `world.setContactListener(&listener)` to trigger impact synthesis from `ContactEvent::normalImpulse` and `approachSpeed`.
  - Events are emitted once per body pair per step (compound / mesh sub-contacts are aggregated); speculative contacts that receive no impulse do not raise `onContactAdded`.
  - `normalImpulse` is the total normal impulse (N·s) delivered over all substeps; `approachSpeed` is the normal approach speed measured before the solve (≥ 0).
  - `onContactRemoved(bodyA, bodyB)` names the pair. Pairs that fall asleep in contact stay "in contact" (no Removed / Added churn on sleep and wake).
- Use `world.queries().raycast(..., QueryComplexity::Visibility, ...)` for acoustic occlusion and material-slot lookup (`RaycastHit::materialSlotId`).

### D. `Cyprisme` Bridge (`<cyphys/bridge/CyprismeBridge.h>`)

```cpp
#include <cyphys/bridge/CyprismeBridge.h>
#include <cyprisme/runtime/Reader.h>

// Dedicated server fast path (zero render page decode):
cyprisme::ReadOptions opts{};
opts.loadAllPages = false;
opts.loadProxiesOnly = true;
opts.loadUserChunks = true;
auto asset = cyprisme::readCyprismeFromFile("prop.cyprisme", opts);

// Loads pre-baked UserChunks (CPHS/CPHC/CPHV) if present, else cooks on demand:
auto phys = cyphys::bridge::cookAssetPhysics(asset.value());
// phys.value.simpleShape, phys.value.complexShape, phys.value.visibilityShape

// Auto-generate SkeletalPhysicsAsset (FittedCapsule or PerBoneConvexHull) from CyprismeAsset::skeletal:
auto skelAsset = cyphys::bridge::cookSkeletalPhysicsFromCyprisme(asset.value());
// Instantiate as Kinematic animated hitboxes, switch full/partial branches to Dynamic or PhysicalAnimation!
// Refit deformable skinned meshes in-place (zero steady-state allocs):
cyphys::bridge::refitDeformableMeshFromCyprismePage(asset.value(), page, boneSkinMatrices, *triMesh, scratchA, scratchB);
```

### E. Future Unreal Engine Plugin (`CyphysUE`)

- Keep Unreal glue strictly inside `CyphysUE` (zero Unreal headers in `Cyphys`).
- Bridge `FVector` (double) ↔ `cyskalyr::DVec3`, `FQuat4f` ↔ `cyskalyr::Quat` (in Cyngine's frame and centimetres), `TaskGraph` ↔ `cyphys::IJobSystem`, and Unreal trace channels ↔ `cyphys::CollisionChannel` + `QueryComplexity`.
