# Cyphys Consumer Handoff (`Cyngine`, `CyECS`, `Cyveyl`, `CyDSP`, `CyphysUE`)

Ready-to-consume CMake package reference for integrating **Cyphys v0.1.0** into **Cyngine**, **CyECS**, **Cyveyl**, **CyDSP**, and a future Unreal Engine plugin (**CyphysUE**).

---

## 1. Installed Package Location & CMake Integration

- Set **`CMAKE_PREFIX_PATH`** to the prefix chosen when installing Cyphys (for example, `build/install` in your checkout).
- Install `Release` (`Cyphys*.lib`) and `Debug` (`Cyphys*d.lib`) separately when both MSVC `/MD` and `/MDd` consumers are needed.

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

At the end of every `PhysicsWorld::step(dt)`, Cyphys publishes a double-buffered snapshot atomically (`memory_order_release`). `Cyveyl` reads transforms lock-free without stalling physics:

```cpp
#include <cyphys/world/PhysicsWorld.h>

cyphys::ReadSnapshotView snap = world.readSnapshot();
for (size_t i = 0; i < snap.count; ++i) {
    const cyphys::BodyTransformSnapshot& b = snap.data[i];
    // b.id (BodyId), b.position (WorldPos double3), b.rotation (Quat), b.linearVelocity, b.sleeping
}
```

For editor/debug visualization, implement `cyphys::IDebugRenderer` and pass it to `world.debugDraw(renderer)`.

### B. `CyECS` / `Cyngine` (Job System & World Ownership)

- Inject the engine thread pool by implementing `cyphys::IJobSystem` (`workerCount()`, `parallelFor(count, grainSize, fn)`) and setting `PhysicsWorldConfig::jobSystem`.
- Store `cyphys::BodyId` (8-byte generational handle) and `cyphys::ConstraintId` directly in ECS components.
- For spaceships / mobile interiors in LWC space (`> 10^8` km), attach a `cyphys::LocalPhysicsGrid` and use `transferBodyToWorld()` / `transferBodyFromWorld()` at airlock boundaries.

### C. `CyDSP` (Physical Impact Audio & Occlusion)

- Implement `cyphys::IContactListener` (`onContactAdded`, `onContactPersisted`, `onContactRemoved`) and register via `world.setContactListener(&listener)` to trigger impact synthesis from `ContactEvent::normalImpulse` and `approachSpeed`.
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
```

### E. Future Unreal Engine Plugin (`CyphysUE`)

- Keep Unreal glue strictly inside `CyphysUE` (zero Unreal headers in `Cyphys`).
- Bridge `FVector` (double) ↔ `cyphys::WorldPos`, `FQuat4f` ↔ `cyphys::Quat`, `TaskGraph` ↔ `cyphys::IJobSystem`, and Unreal trace channels ↔ `cyphys::CollisionChannel` + `QueryComplexity`.
