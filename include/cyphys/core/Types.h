#pragma once

#include <compare>
#include <cstddef>
#include <cstdint>
#include <functional>

namespace cyphys {

inline constexpr size_t kCacheLineSize = 64;
inline constexpr uint32_t kInvalidIndex = 0xFFFFFFFFu;

template <typename Tag>
struct Handle {
    uint32_t index = kInvalidIndex;
    uint32_t generation = 0;

    [[nodiscard]] constexpr bool valid() const noexcept {
        return index != kInvalidIndex && generation != 0;
    }

    [[nodiscard]] constexpr uint64_t packed() const noexcept {
        return (static_cast<uint64_t>(generation) << 32) | static_cast<uint64_t>(index);
    }

    [[nodiscard]] static constexpr Handle fromPacked(uint64_t v) noexcept {
        return Handle{
            static_cast<uint32_t>(v & 0xFFFFFFFFull),
            static_cast<uint32_t>(v >> 32),
        };
    }

    [[nodiscard]] static constexpr Handle invalid() noexcept {
        return Handle{kInvalidIndex, 0};
    }

    [[nodiscard]] constexpr bool operator==(const Handle& other) const noexcept = default;
    [[nodiscard]] constexpr auto operator<=>(const Handle& other) const noexcept {
        return packed() <=> other.packed();
    }
};

struct BodyIdTag {};
struct ShapeIdTag {};
struct ConstraintIdTag {};
struct GridIdTag {};
struct SoftBodyIdTag {};

using BodyId = Handle<BodyIdTag>;
using ShapeId = Handle<ShapeIdTag>;
using ConstraintId = Handle<ConstraintIdTag>;
using GridId = Handle<GridIdTag>;
using SoftBodyId = Handle<SoftBodyIdTag>;

static_assert(sizeof(BodyId) == 8, "BodyId must be 8 bytes");
static_assert(sizeof(ShapeId) == 8, "ShapeId must be 8 bytes");
static_assert(sizeof(ConstraintId) == 8, "ConstraintId must be 8 bytes");
static_assert(sizeof(GridId) == 8, "GridId must be 8 bytes");

} // namespace cyphys

namespace std {
template <typename Tag>
struct hash<cyphys::Handle<Tag>> {
    size_t operator()(const cyphys::Handle<Tag>& h) const noexcept {
        return std::hash<uint64_t>{}(h.packed());
    }
};
} // namespace std
