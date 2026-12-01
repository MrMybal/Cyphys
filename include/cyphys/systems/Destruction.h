#pragma once

#include "cyphys/constraints/Joints.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>
#include "cyphys/world/PhysicsWorld.h"

#include <cstdint>
#include <vector>

namespace cyphys {

struct FractureBond {
    uint32_t chunkA = 0;
    uint32_t chunkB = 0;
    ConstraintId jointId = ConstraintId::invalid();
};

/// Destructible cluster composed of rigid-body chunks bonded by a breakable Fixed-joint constraint graph.
/// Owns its chunk bodies and bond joints (destroyed with the object or on rebuild). Not copyable.
/// The PhysicsWorld and JointManager must outlive the cluster.
class FractureCluster {
public:
    FractureCluster(PhysicsWorld& world, JointManager& joints);
    ~FractureCluster();

    FractureCluster(const FractureCluster&) = delete;
    FractureCluster& operator=(const FractureCluster&) = delete;

    /// Destroys every chunk body and bond joint created by this cluster.
    void destroy();

    /// Builds a 3D grid of breakable box chunks bonded to their 6-connected neighbors
    /// (any previously built grid is destroyed first).
    void buildBoxGrid(
        const cyskalyr::DVec3& origin,
        uint32_t nx,
        uint32_t ny,
        uint32_t nz,
        const cyskalyr::Vec3& chunkHalfExtents,
        float chunkMass,
        float bondBreakForce,
        float bondBreakTorque);

    /// Applies a radial explosion impulse around epicenter, waking chunks and fracturing overstressed bonds.
    void applyExplosion(const cyskalyr::DVec3& epicenter, float impulseStrength, float radius);

    /// Counts how many intact (non-broken) bonds remain.
    [[nodiscard]] size_t intactBondCount() const noexcept;

    /// Computes the number of disconnected fragment islands via BFS over intact bonds.
    [[nodiscard]] size_t connectedFragmentCount() const;

    [[nodiscard]] const std::vector<BodyId>& chunks() const noexcept { return chunks_; }
    [[nodiscard]] const std::vector<FractureBond>& bonds() const noexcept { return bonds_; }

private:
    PhysicsWorld& world_;
    JointManager& joints_;
    std::vector<BodyId> chunks_;
    std::vector<FractureBond> bonds_;
};

} // namespace cyphys
