#pragma once

#include <cstdint>

namespace cyphys {

inline constexpr uint32_t kVersionMajor = 0;
inline constexpr uint32_t kVersionMinor = 5;
inline constexpr uint32_t kVersionPatch = 0;

[[nodiscard]] constexpr const char* versionString() noexcept {
    return "0.5.0";
}

} // namespace cyphys
