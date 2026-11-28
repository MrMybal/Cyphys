#include "cyphys/core/Hash.h"

namespace cyphys {

void Hasher64::writeBytes(const void* data, size_t size) noexcept {
    const auto* bytes = static_cast<const uint8_t*>(data);
    for (size_t i = 0; i < size; ++i) {
        writeU8(bytes[i]);
    }
}

uint64_t hashBytes64(const void* data, size_t size, uint64_t seed) noexcept {
    Hasher64 h(seed);
    h.writeBytes(data, size);
    return h.finish();
}

} // namespace cyphys
