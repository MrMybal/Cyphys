#pragma once

#include "cyphys/collision/NarrowPhase.h"
#include "cyphys/dynamics/BodyStorage.h"

#include <cstdint>
#include <utility>
#include <vector>

namespace cyphys {

struct Island {
    cyskalyr::DVec3 origin{}; // world position the island's f32 simulation frame is relative to (cm)
    std::vector<uint32_t> bodyIndices;
    std::vector<uint32_t> manifoldIndices;
    std::vector<uint32_t> constraintIndices;
    bool allSleeping = false;
    /// True when a contact or a joint links this island to a moving kinematic body: the island must not sleep.
    bool touchesMovingKinematic = false;
};

/// Deterministic Union-Find island builder (guarantees canonical body & contact ordering).
/// Only awake dynamic bodies and bodies referenced by a contact / joint this step are processed: untouched
/// sleeping bodies never produce an island, and cost nothing when the caller passes the list of moving bodies.
class IslandBuilder {
public:
    /// Builds islands into `outIslands` without shrinking its capacity. Returns the active island count.
    ///
    /// `movingBodies`, when given, must be what BodyStorage::collectMoving returns for `bodies` as they are now.
    /// The islands are the same with or without it; with it, the slots of sleeping bodies are not visited, unless
    /// so many sleeping bodies are referenced by a contact or a joint that visiting every slot is cheaper.
    size_t build(
        const BodyStorage& bodies,
        const std::vector<ContactManifold>& manifolds,
        const std::vector<std::pair<uint32_t, uint32_t>>& constraintBodyPairs,
        std::vector<Island>& outIslands,
        const std::vector<uint32_t>* movingBodies = nullptr);

private:
    uint32_t findRoot(uint32_t x) noexcept;
    void unite(uint32_t a, uint32_t b) noexcept;
    void touch(uint32_t x) noexcept;

    std::vector<uint32_t> parent_;
    std::vector<uint32_t> stamp_;
    std::vector<int32_t> rootToIsland_;
    uint32_t epoch_ = 0;
    /// Sleeping bodies stamped this step, when the caller gave the moving bodies.
    std::vector<uint32_t> stampedAsleep_;
};

} // namespace cyphys
