# Binary Format `.cyphys` & `.cyprisme` `UserChunk` Integration

## Standalone `.cyphys` Container

Portable, deterministic little-endian binary format implemented in [BinaryCodec.h](../include/cyphys/cook/BinaryCodec.h):

| Offset | Size | Field |
| --- | --- | --- |
| `0` | 4 B | Magic `0x48505943` (`"CYPH"`) |
| `4` | 4 B | Format version (`1`) |
| `8` | N B | Shape payload (`ShapeType`, `ShapeFlags`, shape-specific geometry, BVH8 + BVH4 nodes, `activeEdges`, `surfaceFlags`, `materialSlotId`, optional UV0) |
| `8 + N` | 8 B | `Hasher64` integrity checksum over bytes `[0 .. 8+N)` |

Negative zero (`-0.0f`) is canonicalized to `+0.0f` during serialization so cooked `.cyphys` blobs are bit-reproducible across runs.

## Embedding inside `.cyprisme` `UserChunks`

`Cyphys::CyprismeBridge` defines three canonical FourCCs stored inside `cyprisme::CyprismeAsset::userChunks`:

- `CPHS` (`kCyphysSimpleChunkFourCC`): serialized Simple Collision shape (`ConvexHullShape` / `CompoundShape`).
- `CPHC` (`kCyphysComplexChunkFourCC`): serialized Complex Collision `TriangleMeshShape` (BVH4/BVH8 + active edges).
- `CPHV` (`kCyphysVisibilityChunkFourCC`): serialized Visibility `TriangleMeshShape` (BVH4/BVH8 + `TriangleSurfaceFlags` + `AlphaTested` UV0s).

Dedicated servers and headless physics tools can load a `.cyprisme` file with `ReadOptions{.loadAllPages = false, .loadProxiesOnly = true, .loadUserChunks = true}` and deserialize pre-cooked Cyphys shapes immediately with **zero render-page decompression**.
