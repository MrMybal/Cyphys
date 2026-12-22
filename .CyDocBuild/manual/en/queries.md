---
id: queries
title: Collision and visibility queries
description: Select shape complexity, filters and query results.
section: Manual
order: 40
parent: simulation
revision: 1
---

## Choose the geometry {#complexity}

A body may provide three shapes. Set `QueryFilter::complexity` explicitly:

| Value | Geometry and use |
| --- | --- |
| `QueryComplexity::Simple` | Primitives, convex or compound geometry for gameplay. |
| `QueryComplexity::Complex` | Detailed triangle mesh for precise surface queries. |
| `QueryComplexity::Visibility` | Visibility geometry with material slots and optional UV alpha testing. |

Supply the corresponding shapes in `BodyDesc`. Channels and block/overlap masks determine eligible interactions. Use `ignoreBody` to exclude the querying actor's body and `layerMask` to restrict broad-phase layers.

## Cast a ray {#raycast}

This fragment assumes an existing `PhysicsWorld world`:

```cpp
cyphys::QueryFilter filter;
filter.complexity = cyphys::QueryComplexity::Simple;
cyphys::RaycastHit hit;
if (world.queries().raycast({0, 10, 0}, {0, -1, 0}, 100.0f, filter, hit)) {
    const cyphys::BodyId body = hit.bodyId;
    (void)body;
}
```

Use a normalized direction and a positive maximum distance. Read `position`, `normal`, `distance`, `subIndex`, `materialSlotId`, `uvU` and `uvV` from a successful `RaycastHit`. `raycastAll` writes multiple hits into a caller-owned vector.

## Sweeps, overlaps and alpha {#other}

`shapeCast` sweeps a shape and start transform along a direction; its hit includes a fraction. `overlap` collects bodies intersecting a query shape at a transform. The swept shape is convex, or a compound of convex shapes; the shape of an overlap may be of any kind. Meshes and height fields are surfaces: an object inside a closed mesh does not touch it.

For Visibility queries, `AlphaTestCallback` receives the body ID, triangle index, material slot and UV coordinates. Return whether the sample should count as opaque. The host supplies texture/material access; Cyphys does not import graphics API headers or sample renderer textures itself.

Cook triangle meshes with [the cooker](doc:cooking) to build BVHs and active-edge flags. These flags reduce unwanted seam contacts on tessellated surfaces. The `SimpleComplexVisibilityQueries` example demonstrates the three categories.
