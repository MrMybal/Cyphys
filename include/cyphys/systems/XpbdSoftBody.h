#pragma once

#include "cyphys/math/Lwc.h"
#include "cyphys/world/PhysicsWorld.h"

#include <cstdint>
#include <vector>

namespace cyphys {

struct XpbdParticle {
    Vec3 position = Vec3::zero();     // local to soft-body IslandFrame
    Vec3 prevPosition = Vec3::zero();
    Vec3 velocity = Vec3::zero();
    float invMass = 1.0f;             // 0 = pinned/static
};

struct XpbdDistanceConstraint {
    uint32_t i = 0;
    uint32_t j = 0;
    float restLength = 0.1f;
    float compliance = 0.0f;          // alpha = 1 / stiffness (0 = infinitely stiff)
};

struct XpbdSettings {
    uint32_t substeps = 6;
    uint32_t constraintIterations = 3;
    float damping = 0.02f;
    float particleRadius = 0.04f;
    float friction = 0.4f;
    bool coupleWithRigidBodies = true;
};

/// Extended Position-Based Dynamics (XPBD) Cloth, Rope, and Soft Body solver with bidirectional rigid-body coupling.
class XpbdSoftBody {
public:
    explicit XpbdSoftBody(const WorldPos& origin = WorldPos::zero(), const XpbdSettings& settings = {});

    /// Builds a cloth grid in the XZ plane starting at origin (optionally pinning the top edge).
    void buildClothGrid(
        uint32_t cols,
        uint32_t rows,
        float spacing,
        float massPerParticle,
        float stretchCompliance,
        float bendCompliance,
        bool pinTopRow = true);

    /// Builds a 1D rope from localStart to localEnd.
    void buildRope(
        const Vec3& localStart,
        const Vec3& localEnd,
        uint32_t segments,
        float massPerParticle,
        float compliance,
        bool pinStart = true);

    uint32_t addParticle(const Vec3& localPos, float mass);
    void addDistanceConstraint(uint32_t i, uint32_t j, float restLength, float compliance);

    /// Steps XPBD substeps and resolves bidirectional contacts against rigid bodies in world.
    void step(PhysicsWorld& world, float dt);

    [[nodiscard]] const std::vector<XpbdParticle>& particles() const noexcept { return particles_; }
    [[nodiscard]] std::vector<XpbdParticle>& particles() noexcept { return particles_; }
    [[nodiscard]] WorldPos particleWorldPosition(size_t idx) const noexcept {
        return frame_.toWorld(particles_[idx].position);
    }
    [[nodiscard]] bool allFinite() const noexcept;

private:
    void resolveRigidBodyContacts(PhysicsWorld& world, float subDt);

    IslandFrame frame_{};
    XpbdSettings settings_{};
    std::vector<XpbdParticle> particles_;
    std::vector<XpbdDistanceConstraint> constraints_;
    std::vector<float> lambdas_;
};

} // namespace cyphys
