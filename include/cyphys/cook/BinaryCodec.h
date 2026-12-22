#pragma once

#include "cyphys/collision/Shape.h"
#include "cyphys/core/Status.h"

#include <cstdint>
#include <memory>
#include <vector>

namespace cyphys::cook {

inline constexpr uint32_t kCyphysMagic = 0x48505943u; // "CYPH" little-endian
/// The newest version. Version 4 adds the materials and the holes of the cells of a HeightField. Version 3 stores the
/// BVH8 of a TriangleMesh quantised (its Bvh8Grid, then QuantizedBvh8Node, 128 bytes per node instead of 228).
/// serializeShape writes version 3 unless the shape needs version 4: files without such a terrain are the same as
/// before, and older builds read them. Version 2 (float BVH8; Cyngine's frame and unit: +X forward, +Y right, +Z up,
/// 1 unit = 1 cm) is still read. Version 1 (Y up, metres, Cyphys 0.1) is refused: cook those assets again.
inline constexpr uint32_t kCyphysFormatVersion = 4;
/// The oldest version deserializeShape still reads.
inline constexpr uint32_t kCyphysOldestReadableVersion = 2;

/// Maximum CompoundShape nesting accepted by the codec (root shape = depth 0). Deeper inputs are
/// rejected by both serializeShape (InvalidArgument) and deserializeShape (CorruptData) so a
/// hostile file can never drive the recursive decoder into a stack overflow.
inline constexpr uint32_t kCyphysMaxCompoundDepth = 16;

/// Serializes any Cyphys Shape into a deterministic, portable little-endian .cyphys binary blob.
/// Never throws: allocation failure is reported as StatusCode::OutOfMemory.
[[nodiscard]] Status serializeShape(const Shape& shape, std::vector<uint8_t>& outBytes) noexcept;

/// Deserializes a .cyphys binary blob back into a Shape.
/// Verifies magic, version and the Hash64 checksum, bounds every element count by the remaining
/// input size (no allocation larger than the input can be requested), then semantically validates
/// the decoded geometry (indices vs vertex counts, face ranges, BVH topology/depth, HeightField
/// dimensions, finite floats, Compound depth <= kCyphysMaxCompoundDepth, no trailing bytes).
/// Malformed input yields StatusCode::CorruptData; it never throws and never crashes.
[[nodiscard]] Result<std::shared_ptr<Shape>> deserializeShape(const uint8_t* data, size_t size) noexcept;

[[nodiscard]] inline Result<std::shared_ptr<Shape>> deserializeShape(const std::vector<uint8_t>& bytes) noexcept {
    return deserializeShape(bytes.data(), bytes.size());
}

} // namespace cyphys::cook
