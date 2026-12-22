#include <CyInsightLib/Macros.hpp>
#include "cyphys/systems/Destruction.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/world/SavedState.h"

#include <cmath>
#include <queue>

namespace cyphys {

FractureCluster::FractureCluster(PhysicsWorld& world, JointManager& joints)
    : world_(world), joints_(joints) {}

FractureCluster::~FractureCluster() {
    destroy();
}

void FractureCluster::destroy() {
    // Joints first (they reference the chunk bodies). Broken joints are still owned slots: destroy them too.
    for (const auto& b : bonds_) {
        if (joints_.isValid(b.jointId)) {
            joints_.destroyJoint(b.jointId);
        }
    }
    for (BodyId id : chunks_) {
        if (world_.isBodyValid(id)) {
            world_.destroyBody(id);
        }
    }
    bonds_.clear();
    chunks_.clear();
}

void FractureCluster::buildBoxGrid(
    const cyskalyr::DVec3& origin,
    uint32_t nx,
    uint32_t ny,
    uint32_t nz,
    const cyskalyr::Vec3& chunkHalfExtents,
    float chunkMass,
    float bondBreakForce,
    float bondBreakTorque) {
    destroy();
    if (nx == 0 || ny == 0 || nz == 0) return;

    auto shape = std::make_shared<BoxShape>(chunkHalfExtents);
    const cyskalyr::Vec3 step = chunkHalfExtents * 2.0f;

    auto gridIdx = [nx, ny](uint32_t x, uint32_t y, uint32_t z) {
        return (z * ny + y) * nx + x;
    };

    chunks_.resize(static_cast<size_t>(nx) * ny * nz, BodyId::invalid());
    for (uint32_t z = 0; z < nz; ++z) {
        for (uint32_t y = 0; y < ny; ++y) {
            for (uint32_t x = 0; x < nx; ++x) {
                BodyDesc bd{};
                bd.motionType = MotionType::Dynamic;
                bd.shape = shape;
                bd.massOverride = chunkMass;
                bd.transform.translation = origin + cyskalyr::DVec3{
                    static_cast<double>(x) * step.x,
                    static_cast<double>(y) * step.y,
                    static_cast<double>(z) * step.z,
                };
                bd.material.friction = 0.6f;
                chunks_[gridIdx(x, y, z)] = world_.createBody(bd);
            }
        }
    }

    auto addBond = [&](uint32_t a, uint32_t b, const cyskalyr::Vec3& offsetFromA) {
        JointDesc jd{};
        jd.type = JointType::Fixed;
        jd.bodyA = chunks_[a];
        jd.bodyB = chunks_[b];
        jd.localFrameA.translation = offsetFromA;
        jd.localFrameB.translation = -offsetFromA;
        jd.breakForce = bondBreakForce;
        jd.breakTorque = bondBreakTorque;
        const ConstraintId jid = joints_.createJoint(jd);
        bonds_.push_back(FractureBond{a, b, jid});
    };

    for (uint32_t z = 0; z < nz; ++z) {
        for (uint32_t y = 0; y < ny; ++y) {
            for (uint32_t x = 0; x < nx; ++x) {
                const uint32_t cur = gridIdx(x, y, z);
                if (x + 1 < nx) addBond(cur, gridIdx(x + 1, y, z), {chunkHalfExtents.x, 0.0f, 0.0f});
                if (y + 1 < ny) addBond(cur, gridIdx(x, y + 1, z), {0.0f, chunkHalfExtents.y, 0.0f});
                if (z + 1 < nz) addBond(cur, gridIdx(x, y, z + 1), {0.0f, 0.0f, chunkHalfExtents.z});
            }
        }
    }
}

void FractureCluster::applyExplosion(const cyskalyr::DVec3& epicenter, float impulseStrength, float radius) {
    CYI_SCOPE("Cyphys/Fracture/explosion");
    if (radius <= 1e-12f) return;
    for (BodyId id : chunks_) {
        if (!world_.isBodyValid(id)) continue;
        const cyskalyr::DVec3 delta = world_.getBodyTransform(id).translation - epicenter;
        const double dist = cyskalyr::length(delta);
        if (dist >= static_cast<double>(radius)) continue;
        const cyskalyr::Vec3 dir = (dist > 1e-2) ? cyskalyr::Vec3(cyskalyr::normalizeOr(delta, cyskalyr::DVec3::zero(), 1e-12)) : cyskalyr::Vec3::unitZ(); // cm; at the epicentre: up
        const float falloff = 1.0f - static_cast<float>(dist / static_cast<double>(radius));
        world_.applyImpulse(id, dir * (impulseStrength * falloff));
    }
}

size_t FractureCluster::intactBondCount() const noexcept {
    size_t count = 0;
    for (const auto& b : bonds_) {
        if (!joints_.isBroken(b.jointId)) {
            ++count;
        }
    }
    return count;
}

size_t FractureCluster::connectedFragmentCount() const {
    const size_t n = chunks_.size();
    if (n == 0) return 0;

    std::vector<std::vector<uint32_t>> adj(n);
    for (const auto& b : bonds_) {
        if (joints_.isBroken(b.jointId)) continue;
        adj[b.chunkA].push_back(b.chunkB);
        adj[b.chunkB].push_back(b.chunkA);
    }

    std::vector<uint8_t> visited(n, 0);
    size_t components = 0;
    std::queue<uint32_t> q;

    for (size_t i = 0; i < n; ++i) {
        if (visited[i]) continue;
        ++components;
        visited[i] = 1;
        q.push(static_cast<uint32_t>(i));
        while (!q.empty()) {
            const uint32_t u = q.front();
            q.pop();
            for (uint32_t v : adj[u]) {
                if (!visited[v]) {
                    visited[v] = 1;
                    q.push(v);
                }
            }
        }
    }
    return components;
}

namespace {

constexpr uint32_t kClusterState = 0x54535543u; // "CUST"

} // namespace

void FractureCluster::saveState(StateWriter& out) const {
    static_assert(sizeof(FractureBond) == 16, "no padding in a saved state");
    out.begin(kClusterState);
    out.list(chunks_);
    out.list(bonds_);
}

Status FractureCluster::restoreState(StateReader& in) {
    if (!in.begin(kClusterState)) return in.status();
    const auto chunks = in.list<BodyId>();
    const auto bonds = in.list<FractureBond>();
    for (size_t i = 0; i < bonds.count; ++i) {
        const FractureBond bond = bonds[i];
        if (bond.chunkA >= chunks.count || bond.chunkB >= chunks.count) in.fail();
    }
    if (in.ok()) {
        chunks_.resize(chunks.count);
        chunks.copyTo(chunks_.data());
        bonds_.resize(bonds.count);
        bonds.copyTo(bonds_.data());
    }
    return in.status();
}

} // namespace cyphys
