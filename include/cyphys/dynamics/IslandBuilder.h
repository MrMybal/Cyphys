#pragma once

#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/dynamics/BodyStorage.h"

#include <cstdint>
#include <utility>
#include <vector>

namespace cyphys {

struct Island {
    IslandFrame frame{};
    std::vector<uint32_t> bodyIndices;
    std::vector<uint32_t> manifoldIndices;
    std::vector<uint32_t> constraintIndices;
    bool allSleeping = false;
};

/// Deterministic Union-Find island builder (guarantees canonical body & contact ordering).
class IslandBuilder {
public:
    /// Builds islands into `outIslands` without shrinking its capacity. Returns the active island count.
    size_t build(
        const BodyStorage& bodies,
        const std::vector<ContactManifold>& manifolds,
        const std::vector<std::pair<uint32_t, uint32_t>>& constraintBodyPairs,
        std::vector<Island>& outIslands);

private:
    uint32_t findRoot(uint32_t x) noexcept;
    void unite(uint32_t a, uint32_t b) noexcept;

    std::vector<uint32_t> parent_;
    std::vector<uint32_t> rank_;
    std::vector<int32_t> rootToIsland_;
};

} // namespace cyphys
