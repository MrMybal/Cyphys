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

### Decoder hardening (format version `1`, layout unchanged)

`deserializeShape` treats every blob as untrusted. It is `noexcept`: allocation failure is reported as
`StatusCode::OutOfMemory`, every malformed input as `StatusCode::CorruptData` (never a crash or an exception).

- **Bounded allocations**: each element count (`u32`) is checked against the bytes that remain before
  anything is allocated (`count <= remaining / minElementSize`), so no request can exceed the input size.
- **Structure**: Compound nesting is limited to `kCyphysMaxCompoundDepth` (16, root = 0; the encoder
  refuses deeper shapes too), and no trailing bytes may follow the root shape.
- **Semantic validation per shape**:
  - primitives: finite, non-negative dimensions;
  - `ConvexHull`: finite vertices / planes, every face index `< vertexCount`, `firstIndex + indexCount <= indexCount`
    and `indexCount >= 3` per face, finite positive volume, finite center of mass and inertia;
  - `Compound`: finite child transforms with a (near) unit quaternion;
  - `TriangleMesh`: finite bounds and vertices, triangle indices `< vertexCount`; for BVH8 and BVH4:
    `1 <= childCount <= arity`, internal child index strictly greater than its parent (pre-order) and
    `< nodeCount`, each internal node referenced exactly once, leaf ranges inside the triangle array,
    finite child bounds, and depth `<= kMaxBvh8Depth` (18) / `kMaxBvh4Depth` (42);
  - `HeightField`: `width, height >= 2`, `sampleCount == width * height`, finite positive cell sizes, finite samples.

### Cooked BVH guarantees

`cookTriangleMesh` rejects meshes above `kMaxBvhTriangles` (2^24, the 24-bit `firstTri` of a leaf
reference) and guarantees `BVH8 depth <= 18`, `BVH4 depth <= 42` (root = 1). With fixed 128-entry
traversal stacks, the worst-case need is `(arity - 1) * depth + 1 <= 128`, so no subtree can be dropped.
SAH is used down to BVH2 depth 30, then balanced median splits; if the area-greedy wide collapse would be
deeper than the bound, a breadth-first collapse (>= 3 BVH2 levels per BVH8 level) is used instead.

## Embedding inside `.cyprisme` `UserChunks`

`Cyphys::CyprismeBridge` defines three canonical FourCCs stored inside `cyprisme::CyprismeAsset::userChunks`:

- `CPHS` (`kCyphysSimpleChunkFourCC`): serialized Simple Collision shape (`ConvexHullShape` / `CompoundShape`).
- `CPHC` (`kCyphysComplexChunkFourCC`): serialized Complex Collision `TriangleMeshShape` (BVH4/BVH8 + active edges).
- `CPHV` (`kCyphysVisibilityChunkFourCC`): serialized Visibility `TriangleMeshShape` (BVH4/BVH8 + `TriangleSurfaceFlags` + `AlphaTested` UV0s).

Dedicated servers and headless physics tools can load a `.cyprisme` file with `ReadOptions{.loadAllPages = false, .loadProxiesOnly = true, .loadUserChunks = true}` and deserialize pre-cooked Cyphys shapes immediately with **zero render-page decompression**.
