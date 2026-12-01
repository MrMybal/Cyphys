#pragma once

#include <cstdint>

namespace cyphys {

inline constexpr uint32_t kVersionMajor = 0;
inline constexpr uint32_t kVersionMinor = 3;
inline constexpr uint32_t kVersionPatch = 1;

[[nodiscard]] constexpr const char* versionString() noexcept {
    return "0.3.1";
}

} // namespace cyphys
