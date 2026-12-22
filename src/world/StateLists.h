#pragma once

#include "cyphys/core/Types.h"
#include "cyphys/world/SavedState.h"

#include <cstdint>
#include <utility>
#include <vector>

namespace cyphys {

/// Pairs of bodies in a saved state: the collision exclusions an object owns.
using BodyPairs = std::vector<std::pair<BodyId, BodyId>>;

inline void saveBodyPairs(StateWriter& out, const BodyPairs& pairs) {
    out(static_cast<uint32_t>(pairs.size()));
    out.column<BodyId>(pairs.size(), [&pairs](size_t i) { return pairs[i].first; });
    out.column<BodyId>(pairs.size(), [&pairs](size_t i) { return pairs[i].second; });
}

inline void readBodyPairs(StateReader& in, BodyPairs& pairs) {
    uint32_t count = 0;
    in(count);
    const auto first = in.array<BodyId>(count);
    const auto second = in.array<BodyId>(count);
    pairs.clear();
    if (!in.ok()) return;
    pairs.reserve(count);
    for (uint32_t i = 0; i < count; ++i) {
        pairs.emplace_back(first[i], second[i]);
    }
}

} // namespace cyphys
