# Binary Format `.cyphys` & `.cyprisme` `UserChunk` Integration

## Standalone `.cyphys` Container

Portable, deterministic little-endian binary format implemented in [BinaryCodec.h](../include/cyphys/cook/BinaryCodec.h):

| Offset | Size | Field |
| --- | --- | --- |
| `0` | 4 B | Magic `0x48505943` (`"CYPH"`) |
| `4` | 4 B | Format version (`3` is written, or `4` when the shape needs it; `2` is still read) |
| `8` | N B | Shape payload (`ShapeType`, `ShapeFlags`, shape-specific geometry, quantised BVH8 + BVH4 nodes, `activeEdges`, `surfaceFlags`, `materialSlotId`, optional UV0) |
| `8 + N` | 8 B | `Hasher64` integrity checksum over bytes `[0 .. 8+N)` |

Negative zero (`-0.0f`) is canonicalized to `+0.0f` during serialization so cooked `.cyphys` blobs are bit-reproducible across runs.

### Versions

| Version | Content |
| --- | --- |
| `1` | Y up, metres (Cyphys 0.1). Refused (`UnsupportedVersion`): cook the asset again. |
| `2` | Cyngine's frame and unit (+X forward, +Y right, +Z up, 1 unit = 1 cm). BVH8 of a `TriangleMesh` with float bounds. Still read. |
| `3` | As version 2, with the BVH8 of a `TriangleMesh` quantised. Written by `serializeShape` for every shape that does not need version 4: its files are the same as before, and builds that stop at version 3 read them. |
| `4` | As version 3, with the materials and the holes of the cells of a `HeightField`. Written when a height field in the shape has some. |

### BVH8 of a `TriangleMesh`

Version 3, after the UVs:

| Size | Field |
| --- | --- |
| 4 B | node count |
| 12 B | grid origin (`Bvh8Grid::origin`, 3 floats) |
| 3 B | grid exponents (`Bvh8Grid::exponent`, signed bytes: one step is `2^exponent` cm per axis) |
| 1 B | zero |
| 128 B per node | `lower[axis][child]` (24 x `u16`), `upper[axis][child]` (24 x `u16`), `childRef[child]` (8 x `u32`) |

A box is stored in grid steps from the origin, lower corner rounded down and upper corner rounded up (at most 65534).
The slots of a node are used from the first; an unused slot has `lower[0] == 0xFFFF`. A child without a box (it
overlaps nothing) has `lower[1] == 0xFFFF`. `childRef` is a node index, or a leaf when its high bit is set
(24 bits of first triangle, 7 bits of triangle count).

Version 2 stores, per node, `childCount` (`u32`) then for each of the 8 slots six float bounds (min x, y, z,
max x, y, z) and `childRef`: 228 bytes. Reading it builds the quantised nodes.

The BVH4 follows in both versions: node count, then per node `childCount` and four slots of six float bounds and
`childRef`.

### Cells of a `HeightField`

Version 4, after the samples: a count (`u32`), `0` or `(width - 1) * (height - 1)`, then one `u16` per cell, row by row
(`iy * (width - 1) + ix`): its material slot, or `0xFFFF` for a hole (`HeightFieldShape::kHole`).

### Decoder hardening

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
    and depth `<= kMaxBvh8Depth` (18) / `kMaxBvh4Depth` (42); finite child bounds where they are floats (BVH4,
    BVH8 of version 2); for the quantised BVH8 a finite grid origin, grid exponents in `-40 .. 40`, a zero
    padding byte and no child after an unused slot (any stored box is then valid);
  - `HeightField`: `width, height >= 2`, `sampleCount == width * height`, finite positive cell sizes, finite samples, and as many cell materials as cells, or none.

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
