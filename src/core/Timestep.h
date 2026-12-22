#pragma once

#include <cyskalyr/CySkalyr.h>

namespace cyphys {

/// Whether time can advance by dt seconds: neither zero, nor negative, nor infinite, nor NaN, which one step would
/// spread to the whole state. `dt <= 0` alone is false for a NaN, and lets it through.
[[nodiscard]] inline bool isTimestep(float dt) noexcept {
    return dt > 1e-12f && cyskalyr::isFinite(dt);
}

} // namespace cyphys
