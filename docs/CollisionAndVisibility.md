# Collision, Visibility Channels & Unreal Engine Mapping

## Channels & Response Matrix

`CollisionChannel` provides 32 channels (`WorldStatic`, `WorldDynamic`, `Pawn`, `Vehicle`, `Visibility`, `Camera`, `Custom0..Custom25`) with Unreal-compatible pair resolution (`Ignore < Overlap < Block`).

## Simple vs Complex vs Visibility Queries

Every body can carry up to three independent shapes:

| Query Complexity | Shape Tested | Typical Use |
| --- | --- | --- |
| `QueryComplexity::Simple` | `Primitives`, `ConvexHullShape`, `CompoundShape` | Fast gameplay sweeps, rigid-body dynamics, character movement |
| `QueryComplexity::Complex` | `TriangleMeshShape` (BVH4/BVH8 SIMD + anti-ghost active edges) | Exact static world collision, precise projectile impacts |
| `QueryComplexity::Visibility` | Visibility `TriangleMeshShape` + `TriangleSurfaceFlags` + UV0 alpha-test hook | Camera boom, hitscan weapons, picking, foot IK, `CyDSP` audio occlusion |
| `QueryComplexity::Contact` | The simple shape, or else the complex one: what the contacts between bodies use | Predicting what a body will hit (used by the CCD) |
| `QueryComplexity::Any` | Complex, simple, or else visibility | Picking in tools: also finds what only blocks the view |

Characters and wheels use `Complex` (the complex shape, or else the simple one). Like the contacts, they ignore a body that has only a visibility shape.

## Anti-Ghost Collisions (Active Edges)

During `cook::cookTriangleMesh`, `BvhCooker` computes a 3-bit `activeEdges` mask per triangle. Shared edges between coplanar or concave neighbor triangles are marked inactive; `NarrowPhase` clamps contact normals on inactive edges back to the triangle's outward face normal so spheres, boxes, characters, and vehicles glide smoothly across tessellated floors without catching on internal seams.

## Future Unreal Engine Plugin (`CyphysUE`) Mapping

Cyphys was architected so a thin `CyphysUE` plugin can wrap it without touching the C++20 core:
- `ECollisionChannel` → `cyphys::CollisionChannel` (1:1 bit index mapping).
- `FCollisionResponseContainer` → `cyphys::CollisionFilter` (`blockMask` / `overlapMask`).
- `bTraceComplex` → `QueryComplexity::Complex` vs `Simple`; `ECC_Visibility` → `QueryComplexity::Visibility`.
- `FVector` (UE5 LWC `double`) → `cyskalyr::DVec3` zero-loss conversion (Cyngine's frame, centimetres).
- Unreal `TaskGraph` → custom `cyphys::IJobSystem` adapter injected into `PhysicsWorldConfig::jobSystem`.
- Chaos `FBodyInstance` / `FConstraintInstance` → `BodyId` / `ConstraintId`.
