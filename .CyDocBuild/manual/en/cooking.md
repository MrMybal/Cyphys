---
id: cooking
title: Cook and store shapes
description: Prepare convex and mesh collision data and serialize it.
section: Manual
order: 70
parent: overview
revision: 3
---

## Choose a shape {#shapes}

Use primitives for inexpensive simple collision. Convex cooking builds hulls and compound decompositions. Triangle-mesh cooking builds BVH4/BVH8 acceleration structures and active-edge information for detailed collision and queries. Height fields are available for terrain.

Link `Cyphys::Cook` or `Cyphys::Cyphys`. Public entry points are in `cyphys/cook/ConvexCooker.h`, `cyphys/cook/BvhCooker.h` and `cyphys/cook/BinaryCodec.h`. Supply geometry in centimetres with +Z up, valid indices and the material/UV data required by your queries.

## Terrain with holes and materials {#terrain}

A `HeightFieldShape` takes a grid of heights and, if you give it, one material slot per cell. `HeightFieldShape::kHole` in place of a slot removes the cell: bodies, characters, cloth and queries go through, to a cave or a cellar made of other shapes. The rim of the opening follows whole cells.

```cpp
std::vector<uint16_t> cells((width - 1) * (height - 1), grass);   // cell (x, y) is at y * (width - 1) + x
cells[y * (width - 1) + x] = cyphys::HeightFieldShape::kHole;     // the mouth of the cave
auto terrain = std::make_shared<cyphys::HeightFieldShape>(width, height, 100.0f, 100.0f, heights, cells);
```

`RaycastHit::materialSlotId`, `ShapeCastHit::materialSlotId` and `CharacterController::groundMaterialSlot()` give the slot of what was touched, for footsteps or impacts: your game says what each slot is. Slots do not change the friction, which is that of the body.

## Serialize a shape {#codec}

With the umbrella header included:

```cpp
std::vector<uint8_t> bytes;
const cyphys::SphereShape sphere(50.0f); // radius, cm
const auto status = cyphys::cook::serializeShape(sphere, bytes);
if (status.ok()) {
    const auto loaded = cyphys::cook::deserializeShape(bytes);
    if (loaded.ok()) {
        const auto shape = loaded.value;
        (void)shape;
    }
}
```

`Status` contains a code and message; `Result<T>` contains a status and value. Check `ok()` before using a result. File I/O around the byte vector is the caller's responsibility, or use [the CLI](doc:cli).

The `.cyphys` container is little-endian, with magic `0x48505943`, its format version (`3`, or `4` with a terrain that has holes or materials), shape payload and a 64-bit integrity hash. The decoder checks magic, version and checksum, and reads versions 2 to 4; a version 1 file (Y up, metres, Cyphys 0.1) is refused with `UnsupportedVersion` and must be cooked again. The format version differs from the library version; the hash is not cryptographic authentication.

## Cyprisme user chunks {#bridge}

The optional bridge cooks Simple, Complex and Visibility shapes from a Cyprisme asset. It stores serialized shapes in user chunks `CPHS`, `CPHC` and `CPHV`. Consumers can load them without decoding rendering pages when the Cyprisme read options include user chunks.

Configure and link [the bridge](doc:integration#bridge) first. Include its header explicitly; it is not a mandatory engine dependency. `cookAssetPhysics` returns the prepared shape set and can reuse baked data when available.
