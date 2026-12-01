---
id: cooking
title: Cook and store shapes
description: Prepare convex and mesh collision data and serialize it.
section: Manual
order: 70
parent: overview
revision: 2
---

## Choose a shape {#shapes}

Use primitives for inexpensive simple collision. Convex cooking builds hulls and compound decompositions. Triangle-mesh cooking builds BVH4/BVH8 acceleration structures and active-edge information for detailed collision and queries. Height fields are available for terrain.

Link `Cyphys::Cook` or `Cyphys::Cyphys`. Public entry points are in `cyphys/cook/ConvexCooker.h`, `cyphys/cook/BvhCooker.h` and `cyphys/cook/BinaryCodec.h`. Supply geometry in centimetres with +Z up, valid indices and the material/UV data required by your queries.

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

The `.cyphys` container is little-endian, with magic `0x48505943`, format version `2` (Cyngine's frame, centimetres), shape payload and a 64-bit integrity hash. The decoder checks magic, version and checksum; a version 1 file (Y up, metres, Cyphys 0.1) is refused with `UnsupportedVersion` and must be cooked again. The format version differs from the library version; the hash is not cryptographic authentication.

## Cyprisme user chunks {#bridge}

The optional bridge cooks Simple, Complex and Visibility shapes from a Cyprisme asset. It stores serialized shapes in user chunks `CPHS`, `CPHC` and `CPHV`. Consumers can load them without decoding rendering pages when the Cyprisme read options include user chunks.

Configure and link [the bridge](doc:integration#bridge) first. Include its header explicitly; it is not a mandatory engine dependency. `cookAssetPhysics` returns the prepared shape set and can reuse baked data when available.
