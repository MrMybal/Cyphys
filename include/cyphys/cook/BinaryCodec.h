#pragma once

#include "cyphys/collision/Shape.h"
#include "cyphys/core/Status.h"

#include <cstdint>
#include <memory>
#include <vector>

namespace cyphys::cook {

inline constexpr uint32_t kCyphysMagic = 0x48505943u; // "CYPH" little-endian
inline constexpr uint32_t kCyphysFormatVersion = 1;

/// Serializes any Cyphys Shape into a deterministic, portable little-endian .cyphys binary blob.
[[nodiscard]] Status serializeShape(const Shape& shape, std::vector<uint8_t>& outBytes);

/// Deserializes a .cyphys binary blob back into a Shape (verifies magic, version, and Hash64 checksum).
[[nodiscard]] Result<std::shared_ptr<Shape>> deserializeShape(const uint8_t* data, size_t size);

[[nodiscard]] inline Result<std::shared_ptr<Shape>> deserializeShape(const std::vector<uint8_t>& bytes) {
    return deserializeShape(bytes.data(), bytes.size());
}

} // namespace cyphys::cook
