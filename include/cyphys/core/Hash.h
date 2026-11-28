#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>

namespace cyphys {

/// Deterministic 64-bit state hasher (FNV-1a + SplitMix64 finalizer).
/// Canonicalizes -0.0f / -0.0 to +0.0 so sign of zero never causes false mismatches.
class Hasher64 {
public:
    static constexpr uint64_t kDefaultSeed = 0xCBF29CE484222325ull;

    explicit constexpr Hasher64(uint64_t seed = kDefaultSeed) noexcept : state_(seed) {}

    void writeBytes(const void* data, size_t size) noexcept;

    void writeU8(uint8_t v) noexcept {
        state_ ^= static_cast<uint64_t>(v);
        state_ *= 0x100000001B3ull;
    }

    void writeU32(uint32_t v) noexcept {
        writeU8(static_cast<uint8_t>(v & 0xFFu));
        writeU8(static_cast<uint8_t>((v >> 8) & 0xFFu));
        writeU8(static_cast<uint8_t>((v >> 16) & 0xFFu));
        writeU8(static_cast<uint8_t>((v >> 24) & 0xFFu));
    }

    void writeI32(int32_t v) noexcept {
        writeU32(static_cast<uint32_t>(v));
    }

    void writeU64(uint64_t v) noexcept {
        writeU32(static_cast<uint32_t>(v & 0xFFFFFFFFull));
        writeU32(static_cast<uint32_t>(v >> 32));
    }

    void writeI64(int64_t v) noexcept {
        writeU64(static_cast<uint64_t>(v));
    }

    void writeFloat(float v) noexcept {
        if (v == 0.0f) {
            v = 0.0f; // canonicalize -0.0f to +0.0f
        }
        writeU32(std::bit_cast<uint32_t>(v));
    }

    void writeDouble(double v) noexcept {
        if (v == 0.0) {
            v = 0.0; // canonicalize -0.0 to +0.0
        }
        writeU64(std::bit_cast<uint64_t>(v));
    }

    [[nodiscard]] uint64_t finish() const noexcept {
        uint64_t z = state_;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    }

private:
    uint64_t state_;
};

[[nodiscard]] uint64_t hashBytes64(const void* data, size_t size, uint64_t seed = Hasher64::kDefaultSeed) noexcept;

} // namespace cyphys
