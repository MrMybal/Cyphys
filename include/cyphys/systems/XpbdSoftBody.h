#pragma once

#include "cyphys/collision/Channels.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>
#include "cyphys/world/PhysicsWorld.h"

#include <cstdint>
#include <memory>
#include <vector>

namespace cyphys {

struct XpbdParticle {
    cyskalyr::Vec3 position = cyskalyr::Vec3::zero();     // relative to the soft body's origin()
    cyskalyr::Vec3 prevPosition = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 velocity = cyskalyr::Vec3::zero();
    float invMass = 1.0f;             // 0 = pinned/static

    static constexpr bool kPlainState = true; // no padding: see SavedState
};

struct XpbdDistanceConstraint {
    uint32_t i = 0;
    uint32_t j = 0;
    float restLength = 10.0f; // cm
    float initialRestLength = 10.0f;
    float compliance = 0.0f;          // alpha = 1 / stiffness, s^2/kg (0 = infinitely stiff)

    static constexpr bool kPlainState = true;
};

/// 3D volumetric tetrahedron constraint preserving signed volume (for squishy 3D soft bodies / tires / cushions).
struct XpbdTetrahedronConstraint {
    uint32_t i0 = 0;
    uint32_t i1 = 0;
    uint32_t i2 = 0;
    uint32_t i3 = 0;
    float restVolume = 0.0f;
    float compliance = 0.0f; // cm^4.s^2/kg on the volume (10^8 times the value in m^4.s^2/kg)

    static constexpr bool kPlainState = true;
};

/// Attaches a soft-body particle to a rigid body or skeletal bone at a body-local anchor.
struct XpbdBodyAttachment {
    uint32_t particleIndex = 0;
    BodyId bodyId = BodyId::invalid();
    cyskalyr::Vec3 localAnchor = cyskalyr::Vec3::zero();
    /// 0.0 = hard kinematic pin to body anchor; > 0.0 = compliant elastic tether with reaction impulse.
    float compliance = 0.0f;

    static constexpr bool kPlainState = true;
};

struct XpbdSettings {
    uint32_t substeps = 6;
    uint32_t constraintIterations = 3;
    float damping = 0.02f;
    float particleRadius = 4.0f; // cm
    float friction = 0.45f;
    bool coupleWithRigidBodies = true;
    /// What the soft body is for the bodies, and what it touches: as for two bodies, both sides must block. A trigger
    /// is never touched.
    CollisionFilter filter{};

    /// Volume multiplier for tetrahedral soft bodies (1.0 = incompressible, > 1.0 = pressurized/inflated).
    float volumePressureScale = 1.0f;

    /// Plastic deformation parameters (0 = purely elastic; > 0 = permanent denting/crumpling beyond yield strain).
    float plasticYieldStrain = 0.0f;
    /// Fraction [0..1] of excess strain permanently absorbed into restLength per constraint iteration.
    float plasticCreepRate = 0.5f;
    /// Maximum fractional change in restLength allowed by plasticity (e.g. 0.5 => [0.5*L0, 1.5*L0]).
    float maxPlasticStrain = 0.5f;
};

/// Extended Position-Based Dynamics (XPBD) solver supporting:
/// - 2D Cloth & 1D Ropes
/// - 3D Volumetric Tetrahedral Soft Bodies (volume conservation / inflation)
/// - Permanent Plastic Deformation (crumpled metal / denting)
/// - Rigid-Body & Skeletal Bone Attachments (`attachParticleToBody`)
/// - Bidirectional collisions against every shape; the one the contacts of the body use (simple, or else complex)
/// - In-place deformable surface refit (`refitSurfaceMesh`)
class XpbdSoftBody {
public:
    explicit XpbdSoftBody(const cyskalyr::DVec3& origin = cyskalyr::DVec3::zero(), const XpbdSettings& settings = {});

    /// Builds a horizontal cloth grid (XY plane) at the local origin: column c at y = c * spacing, row r at
    /// x = r * spacing (cm); row 0 is pinned when pinTopRow. Compliances in s^2/kg (distance constraints).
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
        const cyskalyr::Vec3& localStart,
        const cyskalyr::Vec3& localEnd,
        uint32_t segments,
        float massPerParticle,
        float compliance,
        bool pinStart = true);

    /// Builds a 3D volumetric tetrahedral soft box centered at localCenter with 5-tet alternating cell decomposition.
    void buildTetrahedralBox(
        const cyskalyr::Vec3& localCenter,
        const cyskalyr::Vec3& fullSize,
        uint32_t cellsX,
        uint32_t cellsY,
        uint32_t cellsZ,
        float totalMass,
        float edgeCompliance,
        float volumeCompliance);

    uint32_t addParticle(const cyskalyr::Vec3& localPos, float mass);
    void addDistanceConstraint(uint32_t i, uint32_t j, float restLength, float compliance);
    void addTetrahedronConstraint(uint32_t i0, uint32_t i1, uint32_t i2, uint32_t i3, float compliance);

    /// Attaches a particle to a rigid body / skeletal bone anchor (compliance == 0 pins rigidly).
    void attachParticleToBody(uint32_t particleIndex, BodyId bodyId, const cyskalyr::Vec3& localAnchor, float compliance = 0.0f);
    void clearAttachments();

    /// Steps XPBD substeps, plasticity, attachments, and bidirectional rigid-body contacts.
    void step(PhysicsWorld& world, float dt);

    /// Refits a TriangleMeshShape in place using the soft body's current deformed particle positions.
    /// Uses a per-instance position scratch (allocated once per particle count): not const, so concurrent
    /// refits of the same soft body are visibly a data race instead of a hidden `mutable` one.
    [[nodiscard]] bool refitSurfaceMesh(TriangleMeshShape& targetMesh) noexcept;

    [[nodiscard]] const XpbdSettings& settings() const noexcept { return settings_; }
    void setSettings(const XpbdSettings& s) noexcept { settings_ = s; }

    [[nodiscard]] const std::vector<XpbdParticle>& particles() const noexcept { return particles_; }
    [[nodiscard]] std::vector<XpbdParticle>& particles() noexcept { return particles_; }
    [[nodiscard]] const std::vector<XpbdDistanceConstraint>& distanceConstraints() const noexcept { return constraints_; }
    [[nodiscard]] const std::vector<XpbdTetrahedronConstraint>& tetrahedronConstraints() const noexcept { return tetConstraints_; }
    [[nodiscard]] const std::vector<uint32_t>& surfaceIndices() const noexcept { return surfaceIndices_; }
    /// World position the particles are relative to (cm).
    [[nodiscard]] const cyskalyr::DVec3& origin() const noexcept { return origin_; }

    [[nodiscard]] cyskalyr::DVec3 particleWorldPosition(size_t idx) const noexcept {
        return cyskalyr::toWorld(particles_[idx].position, origin_);
    }

    /// Computes total current signed volume across all tetrahedral elements.
    [[nodiscard]] float currentTotalVolume() const noexcept;
    [[nodiscard]] float restTotalVolume() const noexcept;

    /// Returns average relative plastic strain across all distance constraints (0 if purely elastic).
    [[nodiscard]] float averagePlasticStrain() const noexcept;

    [[nodiscard]] bool allFinite() const noexcept;

    /// See SavedState: the particles, the constraints as plasticity left them, the attachments and the surface; not the
    /// settings. The soft body restored needs not be built. A restore that fails changes nothing.
    void saveState(StateWriter& out) const;
    [[nodiscard]] Status restoreState(StateReader& in);

private:
    /// Rigid body overlapping the soft body's bounds, cached once per substep (bodies do not move during
    /// the soft-body step, only their velocities change through the reaction impulses).
    struct ContactCandidate {
        uint32_t bodyIndex = 0;
        BodyId bodyId = BodyId::invalid();
        const Shape* shape = nullptr;                              // never a compound: one candidate per child
        cyskalyr::RigidTransform localTf = cyskalyr::RigidTransform::identity(); // shape pose in the soft-body frame
        cyskalyr::Aabb localBox = cyskalyr::Aabb::empty();         // shape bounds in the soft-body frame, inflated by particleRadius
    };

    void resolveAttachments(PhysicsWorld& world, float h, float invH2, bool hardPinsOnly);
    void gatherContactCandidates(PhysicsWorld& world, float subDt);
    void addContactCandidates(BodyId id, const Shape& shape, const cyskalyr::RigidTransform& localTf, const cyskalyr::Aabb& softBox);
    void resolveRigidBodyContacts(PhysicsWorld& world, float subDt);
    void updateSolveInvMasses(const PhysicsWorld& world);

    cyskalyr::DVec3 origin_{};
    XpbdSettings settings_{};
    std::vector<XpbdParticle> particles_;
    std::vector<XpbdDistanceConstraint> constraints_;
    std::vector<XpbdTetrahedronConstraint> tetConstraints_;
    std::vector<XpbdBodyAttachment> attachments_;
    std::vector<uint32_t> surfaceIndices_;

    std::vector<float> distLambdas_;
    std::vector<float> tetLambdas_;
    std::vector<float> attachLambdas_;
    /// Inverse masses used by the constraint/contact solve: particle invMass, forced to 0 for hard-pinned
    /// particles so that their neighbours receive the full correction (the pin acts as infinite mass).
    std::vector<float> solveInvMass_;
    std::vector<BodyId> candidateIds_;
    std::vector<ContactCandidate> contactCandidates_;
    std::vector<cyskalyr::Vec3> refitScratch_;
};

} // namespace cyphys
