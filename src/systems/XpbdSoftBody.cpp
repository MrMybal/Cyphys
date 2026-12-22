#include <CyInsightLib/Macros.hpp>
#include "cyphys/systems/XpbdSoftBody.h"
#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/ConvexHullShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/world/SavedState.h"
#include "dynamics/PointVelocity.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <utility>
#include "collision/CompoundFrames.h"
#include "math/PointBounds.h"
#include "core/Timestep.h"

namespace cyphys {

namespace {

inline float signedTetVolume(const cyskalyr::Vec3& p0, const cyskalyr::Vec3& p1, const cyskalyr::Vec3& p2, const cyskalyr::Vec3& p3) noexcept {
    return cyskalyr::dot(p1 - p0, cyskalyr::cross(p2 - p0, p3 - p0)) * (1.0f / 6.0f);
}

cyskalyr::Vec3 closestPtOnTriangleSimple(const cyskalyr::Vec3& p, const cyskalyr::Vec3& a, const cyskalyr::Vec3& b, const cyskalyr::Vec3& c) noexcept {
    const cyskalyr::Vec3 ab = b - a;
    const cyskalyr::Vec3 ac = c - a;
    const cyskalyr::Vec3 ap = p - a;
    const float d1 = cyskalyr::dot(ab, ap), d2 = cyskalyr::dot(ac, ap);
    if (d1 <= 0.0f && d2 <= 0.0f) return a;

    const cyskalyr::Vec3 bp = p - b;
    const float d3 = cyskalyr::dot(ab, bp), d4 = cyskalyr::dot(ac, bp);
    if (d3 >= 0.0f && d4 <= d3) return b;

    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        return a + ab * (d1 / (d1 - d3));
    }

    const cyskalyr::Vec3 cp = p - c;
    const float d5 = cyskalyr::dot(ab, cp), d6 = cyskalyr::dot(ac, cp);
    if (d6 >= 0.0f && d5 <= d6) return c;

    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        return a + ac * (d2 / (d2 - d6));
    }

    const float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }

    const float denom = 1.0f / (va + vb + vc);
    return a + ab * (vb * denom) + ac * (vc * denom);
}

} // namespace

XpbdSoftBody::XpbdSoftBody(const cyskalyr::DVec3& origin, const XpbdSettings& settings)
    : origin_{origin}, settings_(settings) {}

uint32_t XpbdSoftBody::addParticle(const cyskalyr::Vec3& localPos, float mass) {
    XpbdParticle p{};
    p.position = localPos;
    p.prevPosition = localPos;
    p.velocity = cyskalyr::Vec3::zero();
    p.invMass = (mass > 1e-12f) ? (1.0f / mass) : 0.0f;
    const uint32_t id = static_cast<uint32_t>(particles_.size());
    particles_.push_back(p);
    return id;
}

void XpbdSoftBody::addDistanceConstraint(uint32_t i, uint32_t j, float restLength, float compliance) {
    if (i >= particles_.size() || j >= particles_.size() || i == j) return;
    const float rl = (cyskalyr::max)(restLength, 1e-2f); // cm
    constraints_.push_back(XpbdDistanceConstraint{i, j, rl, rl, (cyskalyr::max)(compliance, 0.0f)});
}

void XpbdSoftBody::addTetrahedronConstraint(uint32_t i0, uint32_t i1, uint32_t i2, uint32_t i3, float compliance) {
    if (i0 >= particles_.size() || i1 >= particles_.size()
        || i2 >= particles_.size() || i3 >= particles_.size()) {
        return;
    }
    float vol = signedTetVolume(
        particles_[i0].position, particles_[i1].position,
        particles_[i2].position, particles_[i3].position);
    if (vol < 0.0f) {
        std::swap(i2, i3);
        vol = -vol;
    }
    if (vol <= 1e-3f) return; // cm^3
    tetConstraints_.push_back(XpbdTetrahedronConstraint{i0, i1, i2, i3, vol, (cyskalyr::max)(compliance, 0.0f)});
}

void XpbdSoftBody::attachParticleToBody(
    uint32_t particleIndex,
    BodyId bodyId,
    const cyskalyr::Vec3& localAnchor,
    float compliance) {
    if (particleIndex >= particles_.size() || !bodyId.valid()) return;
    attachments_.push_back(XpbdBodyAttachment{particleIndex, bodyId, localAnchor, (cyskalyr::max)(compliance, 0.0f)});
}

void XpbdSoftBody::clearAttachments() {
    attachments_.clear();
}

void XpbdSoftBody::buildClothGrid(
    uint32_t cols,
    uint32_t rows,
    float spacing,
    float massPerParticle,
    float stretchCompliance,
    float bendCompliance,
    bool pinTopRow) {
    particles_.clear();
    constraints_.clear();
    tetConstraints_.clear();
    attachments_.clear();
    surfaceIndices_.clear();
    if (cols < 2 || rows < 2) return;

    for (uint32_t r = 0; r < rows; ++r) {
        for (uint32_t c = 0; c < cols; ++c) {
            const bool pinned = pinTopRow && (r == 0);
            const cyskalyr::Vec3 pos{
                static_cast<float>(r) * spacing,
                static_cast<float>(c) * spacing,
                0.0f,
            };
            addParticle(pos, pinned ? 0.0f : massPerParticle);
        }
    }

    auto idx = [cols](uint32_t c, uint32_t r) { return r * cols + c; };
    const float diag = spacing * cyskalyr::sqrt(2.0f);

    for (uint32_t r = 0; r < rows; ++r) {
        for (uint32_t c = 0; c < cols; ++c) {
            if (c + 1 < cols) addDistanceConstraint(idx(c, r), idx(c + 1, r), spacing, stretchCompliance);
            if (r + 1 < rows) addDistanceConstraint(idx(c, r), idx(c, r + 1), spacing, stretchCompliance);
            if (c + 1 < cols && r + 1 < rows) {
                addDistanceConstraint(idx(c, r), idx(c + 1, r + 1), diag, stretchCompliance);
                addDistanceConstraint(idx(c + 1, r), idx(c, r + 1), diag, stretchCompliance);
                surfaceIndices_.push_back(idx(c, r));
                surfaceIndices_.push_back(idx(c, r + 1));
                surfaceIndices_.push_back(idx(c + 1, r));
                surfaceIndices_.push_back(idx(c + 1, r));
                surfaceIndices_.push_back(idx(c, r + 1));
                surfaceIndices_.push_back(idx(c + 1, r + 1));
            }
            if (c + 2 < cols) addDistanceConstraint(idx(c, r), idx(c + 2, r), 2.0f * spacing, bendCompliance);
            if (r + 2 < rows) addDistanceConstraint(idx(c, r), idx(c, r + 2), 2.0f * spacing, bendCompliance);
        }
    }
}

void XpbdSoftBody::buildRope(
    const cyskalyr::Vec3& localStart,
    const cyskalyr::Vec3& localEnd,
    uint32_t segments,
    float massPerParticle,
    float compliance,
    bool pinStart) {
    particles_.clear();
    constraints_.clear();
    tetConstraints_.clear();
    attachments_.clear();
    surfaceIndices_.clear();
    if (segments == 0) return;

    const float totalLen = cyskalyr::length(localEnd - localStart);
    const float segLen = (cyskalyr::max)(totalLen / static_cast<float>(segments), 1e-2f); // cm
    for (uint32_t i = 0; i <= segments; ++i) {
        const float t = static_cast<float>(i) / static_cast<float>(segments);
        const cyskalyr::Vec3 p = localStart + (localEnd - localStart) * t;
        addParticle(p, (pinStart && i == 0) ? 0.0f : massPerParticle);
        if (i > 0) {
            addDistanceConstraint(i - 1, i, segLen, compliance);
        }
    }
}

void XpbdSoftBody::buildTetrahedralBox(
    const cyskalyr::Vec3& localCenter,
    const cyskalyr::Vec3& fullSize,
    uint32_t cellsX,
    uint32_t cellsY,
    uint32_t cellsZ,
    float totalMass,
    float edgeCompliance,
    float volumeCompliance) {
    particles_.clear();
    constraints_.clear();
    tetConstraints_.clear();
    attachments_.clear();
    surfaceIndices_.clear();

    if (cellsX == 0 || cellsY == 0 || cellsZ == 0) return;

    const uint32_t nx = cellsX + 1;
    const uint32_t ny = cellsY + 1;
    const uint32_t nz = cellsZ + 1;
    const size_t totalVerts = static_cast<size_t>(nx) * ny * nz;
    const float massPerVert = (cyskalyr::max)(totalMass / static_cast<float>(totalVerts), 1e-4f);

    const cyskalyr::Vec3 half = fullSize * 0.5f;
    const cyskalyr::Vec3 step{
        fullSize.x / static_cast<float>(cellsX),
        fullSize.y / static_cast<float>(cellsY),
        fullSize.z / static_cast<float>(cellsZ),
    };

    auto vIdx = [nx, ny](uint32_t x, uint32_t y, uint32_t z) -> uint32_t {
        return (z * ny + y) * nx + x;
    };

    particles_.reserve(totalVerts);
    for (uint32_t z = 0; z < nz; ++z) {
        for (uint32_t y = 0; y < ny; ++y) {
            for (uint32_t x = 0; x < nx; ++x) {
                const cyskalyr::Vec3 pos{
                    localCenter.x - half.x + static_cast<float>(x) * step.x,
                    localCenter.y - half.y + static_cast<float>(y) * step.y,
                    localCenter.z - half.z + static_cast<float>(z) * step.z,
                };
                addParticle(pos, massPerVert);
            }
        }
    }

    // Deduplicate tetrahedral edges deterministically via ordered set
    std::set<std::pair<uint32_t, uint32_t>> uniqueEdges;
    auto registerTet = [&](uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
        addTetrahedronConstraint(a, b, c, d, volumeCompliance);
        const uint32_t vs[4] = {a, b, c, d};
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                uniqueEdges.insert({(std::min)(vs[i], vs[j]), (std::max)(vs[i], vs[j])});
            }
        }
    };

    // 5-tetrahedron alternating Kuhn decomposition (symmetric & seam-matched across neighboring cubes!)
    for (uint32_t z = 0; z < cellsZ; ++z) {
        for (uint32_t y = 0; y < cellsY; ++y) {
            for (uint32_t x = 0; x < cellsX; ++x) {
                const uint32_t p000 = vIdx(x, y, z);
                const uint32_t p100 = vIdx(x + 1, y, z);
                const uint32_t p010 = vIdx(x, y + 1, z);
                const uint32_t p110 = vIdx(x + 1, y + 1, z);
                const uint32_t p001 = vIdx(x, y, z + 1);
                const uint32_t p101 = vIdx(x + 1, y, z + 1);
                const uint32_t p011 = vIdx(x, y + 1, z + 1);
                const uint32_t p111 = vIdx(x + 1, y + 1, z + 1);

                if (((x + y + z) & 1u) == 0u) {
                    registerTet(p000, p100, p110, p101);
                    registerTet(p000, p110, p010, p011);
                    registerTet(p000, p001, p101, p011);
                    registerTet(p111, p110, p101, p011);
                    registerTet(p000, p110, p101, p011);
                } else {
                    registerTet(p100, p110, p010, p111);
                    registerTet(p000, p100, p010, p001);
                    registerTet(p100, p101, p111, p001);
                    registerTet(p010, p011, p111, p001);
                    registerTet(p100, p010, p111, p001);
                }

                // Emit outer boundary shell triangles (CCW outward) for surface refit/raycasts
                auto addQuad = [&](uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
                    surfaceIndices_.push_back(a); surfaceIndices_.push_back(b); surfaceIndices_.push_back(c);
                    surfaceIndices_.push_back(a); surfaceIndices_.push_back(c); surfaceIndices_.push_back(d);
                };
                if (z == 0)          addQuad(p000, p010, p110, p100);
                if (z + 1 == cellsZ) addQuad(p001, p101, p111, p011);
                if (y == 0)          addQuad(p000, p100, p101, p001);
                if (y + 1 == cellsY) addQuad(p010, p011, p111, p110);
                if (x == 0)          addQuad(p000, p001, p011, p010);
                if (x + 1 == cellsX) addQuad(p100, p110, p111, p101);
            }
        }
    }

    constraints_.reserve(uniqueEdges.size());
    for (const auto& [a, b] : uniqueEdges) {
        const float restLen = cyskalyr::length(particles_[b].position - particles_[a].position);
        addDistanceConstraint(a, b, restLen, edgeCompliance);
    }
}

void XpbdSoftBody::resolveAttachments(PhysicsWorld& world, float h, float invH2, bool hardPinsOnly) {
    if (attachments_.empty()) return;
    if (attachLambdas_.size() < attachments_.size()) {
        attachLambdas_.resize(attachments_.size(), 0.0f);
    }

    for (size_t ai = 0; ai < attachments_.size(); ++ai) {
        const auto& att = attachments_[ai];
        if (att.particleIndex >= particles_.size() || !world.isBodyValid(att.bodyId)) continue;

        const cyskalyr::WorldRigidTransform bodyTf = world.getBodyTransform(att.bodyId);
        const cyskalyr::Vec3 targetLocal = cyskalyr::toCameraRelative(cyskalyr::transformPoint(bodyTf, att.localAnchor), origin_);
        auto& pt = particles_[att.particleIndex];

        if (att.compliance <= 1e-12f) {
            // Hard pin directly tracks rigid body / skeletal bone anchor. It is applied once per substep before
            // the solve; during the solve the particle has an effective inverse mass of 0 (solveInvMass_), so
            // it is never moved and its neighbours take the full correction.
            if (hardPinsOnly) {
                pt.position = targetLocal;
                pt.prevPosition = targetLocal;
            }
            continue;
        }

        const float pW = solveInvMass_[att.particleIndex];
        if (hardPinsOnly || pW <= 0.0f) continue;

        const cyskalyr::Vec3 delta = pt.position - targetLocal;
        const float dist = cyskalyr::length(delta);
        if (dist <= 1e-12f) continue;

        const float bodyInvMass = std::as_const(world).bodies().invMass[att.bodyId.index];
        const float wSum = pW + bodyInvMass;
        if (wSum <= 1e-12f) continue;

        const float alphaTilde = att.compliance * invH2;
        const float dLambda = (-dist - alphaTilde * attachLambdas_[ai]) / (wSum + alphaTilde);
        attachLambdas_[ai] += dLambda;

        const cyskalyr::Vec3 dir = delta * (1.0f / dist);
        pt.position += dir * (dLambda * pW);

        if (bodyInvMass > 0.0f) {
            const cyskalyr::Vec3 reactImp = -dir * (dLambda / h);
            world.applyImpulseAtPoint(att.bodyId, reactImp, cyskalyr::transformPoint(bodyTf, att.localAnchor));
        }
    }
}

void XpbdSoftBody::updateSolveInvMasses(const PhysicsWorld& world) {
    if (solveInvMass_.size() != particles_.size()) {
        solveInvMass_.resize(particles_.size());
    }
    for (size_t i = 0; i < particles_.size(); ++i) {
        solveInvMass_[i] = particles_[i].invMass;
    }
    for (const auto& att : attachments_) {
        if (att.compliance <= 1e-12f && att.particleIndex < particles_.size()
            && world.isBodyValid(att.bodyId)) {
            solveInvMass_[att.particleIndex] = 0.0f;
        }
    }
}

void XpbdSoftBody::gatherContactCandidates(PhysicsWorld& world, float subDt) {
    contactCandidates_.clear();
    candidateIds_.clear();
    if (!settings_.coupleWithRigidBodies || particles_.empty()) return;

    // Soft-body bounds over the substep (start and predicted positions), inflated by the particle radius plus
    // the distance a particle may still travel through constraint corrections during the iterations.
    cyskalyr::Aabb softBox = cyskalyr::merged(
        detail::boundsOfPoints(&particles_[0].position, particles_.size(), sizeof(XpbdParticle)),
        detail::boundsOfPoints(&particles_[0].prevPosition, particles_.size(), sizeof(XpbdParticle)));
    float maxSpeed = 0.0f;
    for (const auto& p : particles_) {
        maxSpeed = (cyskalyr::max)(maxSpeed, cyskalyr::lengthSquared(p.velocity));
    }
    const float pRad = settings_.particleRadius;
    const float margin = pRad + (cyskalyr::max)(5.0f, cyskalyr::sqrt(maxSpeed) * subDt); // cm
    softBox = cyskalyr::inflated(softBox, margin);

    const cyskalyr::DAabb worldBox{cyskalyr::toWorld(softBox.lower, origin_), cyskalyr::toWorld(softBox.upper, origin_)};
    world.queries().queryAabb(kAllBroadPhaseLayers, worldBox, [this](BodyId id) {
        candidateIds_.push_back(id);
    });
    // Deterministic, duplicate-free order (body slot order, as the former full scan).
    std::sort(candidateIds_.begin(), candidateIds_.end(), [](BodyId a, BodyId b) { return a.index < b.index; });
    candidateIds_.erase(std::unique(candidateIds_.begin(), candidateIds_.end()), candidateIds_.end());

    const auto& bodies = std::as_const(world).bodies();
    for (BodyId id : candidateIds_) {
        if (!bodies.isValid(id)) continue;
        const uint32_t bi = id.index;
        // The same bodies and the same shape as for the contacts between bodies (PhysicsWorld).
        if (bodies.isTrigger[bi] != 0
            || CollisionFilter::evaluatePair(settings_.filter, bodies.filters[bi]) != CollisionResponse::Block) {
            continue;
        }
        const Shape* shape = bodies.shapes[bi] ? bodies.shapes[bi].get() : bodies.complexShapes[bi].get();
        if (shape == nullptr) continue;
        addContactCandidates(
            id, *shape,
            cyskalyr::RigidTransform{cyskalyr::toCameraRelative(bodies.positionAt(bi), origin_), bodies.rotationAt(bi)},
            softBox);
    }
}

void XpbdSoftBody::addContactCandidates(
    BodyId id,
    const Shape& shape,
    const cyskalyr::RigidTransform& localTf,
    const cyskalyr::Aabb& softBox) {
    const cyskalyr::Aabb localBox = cyskalyr::inflated(cyskalyr::transformed(localTf, shape.localBounds()), settings_.particleRadius);
    if (!cyskalyr::overlaps(localBox, softBox)) return;
    if (shape.type() == ShapeType::Compound) {
        const auto& compound = static_cast<const CompoundShape&>(shape);
        const cyskalyr::Aabb softInCompound =
            cyskalyr::inflated(cyskalyr::transformed(cyskalyr::inverse(localTf), softBox), 1.01f * settings_.particleRadius + 0.01f);
        compound.queryChildren(softInCompound, [&](uint32_t i) {
            const SubShape& child = compound.children()[i];
            addContactCandidates(id, *child.shape, childPose(localTf, child.localTransform), softBox);
        });
        return;
    }
    contactCandidates_.push_back({id.index, id, &shape, localTf, localBox});
}

void XpbdSoftBody::resolveRigidBodyContacts(PhysicsWorld& world, float subDt) {
    if (!settings_.coupleWithRigidBodies || particles_.empty() || contactCandidates_.empty()) return;

    const auto& bodies = std::as_const(world).bodies();
    const float pRad = settings_.particleRadius;
    const float invSubDt = 1.0f / subDt;

    for (const ContactCandidate& cand : contactCandidates_) {
        const uint32_t bi = cand.bodyIndex;
        if (!bodies.isValid(cand.bodyId)) continue;
        const Shape& shape = *cand.shape;
        const ShapeType st = shape.type();

        const cyskalyr::RigidTransform& bodyLocalTf = cand.localTf;
        const cyskalyr::Aabb& bodyBox = cand.localBox;
        const float bodyInvMass = bodies.invMass[bi];
        const cyskalyr::Vec3 bodyVel = bodies.linearVelocityAt(bi);
        const cyskalyr::Vec3 bodySpin = bodies.angularVelocityAt(bi);
        const cyskalyr::Vec3 bodyCentre = cyskalyr::Vec3(centerOfMass(bodies, bi) - origin_);

        for (size_t pi = 0; pi < particles_.size(); ++pi) {
            auto& pt = particles_[pi];
            const float pW = solveInvMass_[pi];
            if (pW <= 0.0f) continue;
            if (!cyskalyr::contains(bodyBox, pt.position)) continue;

            cyskalyr::Vec3 pushNormal = cyskalyr::Vec3::unitZ();
            float pen = 0.0f;

            if (st == ShapeType::Sphere) {
                const float r = static_cast<const SphereShape&>(shape).radius() + pRad;
                const cyskalyr::Vec3 d = pt.position - bodyLocalTf.translation;
                const float dSq = cyskalyr::lengthSquared(d);
                if (dSq >= r * r) continue;
                const float dist = cyskalyr::sqrt(dSq);
                pushNormal = (dist > kLengthEpsilon) ? (d * (1.0f / dist)) : cyskalyr::Vec3::unitZ();
                pen = r - dist;
            } else if (st == ShapeType::Box) {
                const cyskalyr::Vec3 he = static_cast<const BoxShape&>(shape).halfExtents();
                const cyskalyr::Vec3 pInBox = cyskalyr::inverseTransformPoint(bodyLocalTf, pt.position);
                const cyskalyr::Vec3 clamped = cyskalyr::clamp(pInBox, -he, he);
                const cyskalyr::Vec3 diff = pInBox - clamped;
                const float dSq = cyskalyr::lengthSquared(diff);
                if (dSq >= pRad * pRad) continue;

                cyskalyr::Vec3 localN;
                if (dSq > 1e-12f) {
                    const float dist = cyskalyr::sqrt(dSq);
                    localN = diff * (1.0f / dist);
                    pen = pRad - dist;
                } else {
                    float minD = he.x - cyskalyr::abs(pInBox.x);
                    int ax = 0;
                    if (he.y - cyskalyr::abs(pInBox.y) < minD) { minD = he.y - cyskalyr::abs(pInBox.y); ax = 1; }
                    if (he.z - cyskalyr::abs(pInBox.z) < minD) { minD = he.z - cyskalyr::abs(pInBox.z); ax = 2; }
                    localN = cyskalyr::Vec3::zero();
                    localN[ax] = (pInBox[ax] >= 0.0f) ? 1.0f : -1.0f;
                    pen = minD + pRad;
                }
                pushNormal = cyskalyr::normalizeOr(cyskalyr::transformDirection(bodyLocalTf, localN), cyskalyr::Vec3::unitZ(), 1e-6f);
            } else if (st == ShapeType::Capsule) {
                const auto& cap = static_cast<const CapsuleShape&>(shape);
                const cyskalyr::Vec3 pLocal = cyskalyr::inverseTransformPoint(bodyLocalTf, pt.position);
                const float cz = cyskalyr::clamp(pLocal.z, -cap.halfHeight(), cap.halfHeight());
                const cyskalyr::Vec3 diff = pLocal - cyskalyr::Vec3{0.0f, 0.0f, cz};
                const float r = cap.radius() + pRad;
                const float dSq = cyskalyr::lengthSquared(diff);
                if (dSq >= r * r) continue;
                const float dist = cyskalyr::sqrt(dSq);
                const cyskalyr::Vec3 localN = (dist > kLengthEpsilon) ? (diff * (1.0f / dist)) : cyskalyr::Vec3::unitY();
                pushNormal = cyskalyr::normalizeOr(cyskalyr::transformDirection(bodyLocalTf, localN), cyskalyr::Vec3::unitZ(), 1e-6f);
                pen = r - dist;
            } else if (st == ShapeType::Cylinder) {
                const auto& cylinder = static_cast<const CylinderShape&>(shape);
                const cyskalyr::Vec3 pLocal = cyskalyr::inverseTransformPoint(bodyLocalTf, pt.position);
                const cyskalyr::Vec3 radial{pLocal.x, pLocal.y, 0.0f};
                const float axisDist = cyskalyr::length(radial);
                const cyskalyr::Vec3 outward = (axisDist > kLengthEpsilon) ? (radial * (1.0f / axisDist)) : cyskalyr::Vec3::unitY();
                const cyskalyr::Vec3 along{0.0f, 0.0f, (pLocal.z >= 0.0f) ? 1.0f : -1.0f};
                const float beyondSide = axisDist - cylinder.radius();
                const float beyondCap = cyskalyr::abs(pLocal.z) - cylinder.halfHeight();
                cyskalyr::Vec3 localN;
                if (beyondSide > 0.0f && beyondCap > 0.0f) { // nearest to the rim
                    const float dist = cyskalyr::sqrt(beyondSide * beyondSide + beyondCap * beyondCap);
                    localN = (outward * beyondSide + along * beyondCap) * (1.0f / dist);
                    pen = pRad - dist;
                } else {
                    localN = (beyondSide > beyondCap) ? outward : along;
                    pen = pRad - (cyskalyr::max)(beyondSide, beyondCap);
                }
                if (pen <= 0.0f) continue;
                pushNormal = cyskalyr::normalizeOr(cyskalyr::transformDirection(bodyLocalTf, localN), cyskalyr::Vec3::unitZ(), 1e-6f);
            } else if (st == ShapeType::ConvexHull) {
                const auto& hull = static_cast<const ConvexHullShape&>(shape);
                if (hull.faces().empty()) continue;
                const cyskalyr::Vec3 pLocal = cyskalyr::inverseTransformPoint(bodyLocalTf, pt.position);
                float maxSignedDist = -std::numeric_limits<float>::max();
                cyskalyr::Vec3 bestLocalN = cyskalyr::Vec3::unitZ();
                for (const auto& f : hull.faces()) {
                    const float sd = cyskalyr::dot(f.normal, pLocal) - f.distance;
                    if (sd > maxSignedDist) {
                        maxSignedDist = sd;
                        bestLocalN = f.normal;
                    }
                }
                if (maxSignedDist >= pRad) continue;
                pushNormal = cyskalyr::normalizeOr(cyskalyr::transformDirection(bodyLocalTf, bestLocalN), cyskalyr::Vec3::unitZ(), 1e-6f);
                pen = pRad - maxSignedDist;
            } else if (st == ShapeType::HeightField) {
                const auto& hf = static_cast<const HeightFieldShape&>(shape);
                const cyskalyr::Vec3 pLocal = cyskalyr::inverseTransformPoint(bodyLocalTf, pt.position);
                const cyskalyr::Aabb hb = hf.localBounds();
                if (pLocal.x < hb.lower.x || pLocal.x > hb.upper.x || pLocal.y < hb.lower.y || pLocal.y > hb.upper.y) {
                    continue;
                }
                const float hSurf = hf.interpolateHeight(pLocal.x, pLocal.y);
                if (pLocal.z >= hSurf + pRad) continue;
                if (hf.hasHoles()) {
                    // The ground has an underneath, a cave or a cellar: only what comes from above lands on it.
                    if (hf.materialAt(pLocal.x, pLocal.y) == HeightFieldShape::kHole) continue;
                    const cyskalyr::Vec3 before = cyskalyr::inverseTransformPoint(bodyLocalTf, pt.prevPosition);
                    if (before.z < hf.interpolateHeight(before.x, before.y) - pRad) continue;
                }
                pushNormal = cyskalyr::normalizeOr(cyskalyr::transformDirection(bodyLocalTf, cyskalyr::Vec3::unitZ()), cyskalyr::Vec3::unitZ(), 1e-6f);
                pen = (hSurf + pRad) - pLocal.z;
            } else if (st == ShapeType::TriangleMesh) {
                const auto& mesh = static_cast<const TriangleMeshShape&>(shape);
                const cyskalyr::Vec3 pLocal = cyskalyr::inverseTransformPoint(bodyLocalTf, pt.position);
                const cyskalyr::Aabb pBox = cyskalyr::Aabb::fromCenterExtents(pLocal, {pRad, pRad, pRad});
                float bestPen = 0.0f;
                cyskalyr::Vec3 bestLocalN = cyskalyr::Vec3::unitZ();
                mesh.queryAabbLocal(pBox, [&](uint32_t ti) {
                    const auto& tri = mesh.triangles()[ti];
                    const cyskalyr::Vec3& v0 = mesh.vertices()[tri.i0];
                    const cyskalyr::Vec3& v1 = mesh.vertices()[tri.i1];
                    const cyskalyr::Vec3& v2 = mesh.vertices()[tri.i2];
                    const cyskalyr::Vec3 cp = closestPtOnTriangleSimple(pLocal, v0, v1, v2);
                    const cyskalyr::Vec3 diff = pLocal - cp;
                    const float dSq = cyskalyr::lengthSquared(diff);
                    if (dSq < pRad * pRad) {
                        const float dist = cyskalyr::sqrt(dSq);
                        const float curPen = pRad - dist;
                        if (curPen > bestPen) {
                            bestPen = curPen;
                            const cyskalyr::Vec3 triN = cyskalyr::normalizeOr(cyskalyr::cross(v1 - v0, v2 - v0), cyskalyr::Vec3::unitZ(), 1e-6f);
                            bestLocalN = (dist > kLengthEpsilon) ? (diff * (1.0f / dist)) : triN;
                        }
                    }
                });
                if (bestPen <= 0.0f) continue;
                pushNormal = cyskalyr::normalizeOr(cyskalyr::transformDirection(bodyLocalTf, bestLocalN), cyskalyr::Vec3::unitZ(), 1e-6f);
                pen = bestPen;
            } else {
                continue;
            }

            if (pen <= 0.0f) continue;

            const float wSum = pW + bodyInvMass;
            if (wSum <= 1e-12f) continue;
            const float corrP = pen * (pW / wSum);
            cyskalyr::Vec3 corr = pushNormal * corrP;

            // Surface tangential friction opposing sliding displacement
            if (settings_.friction > 0.0f) {
                const cyskalyr::Vec3 surfaceVel = bodyVel + cyskalyr::cross(bodySpin, pt.position - bodyCentre);
                const cyskalyr::Vec3 relDisp = (pt.position + corr - pt.prevPosition) - surfaceVel * subDt;
                const cyskalyr::Vec3 tangDisp = relDisp - pushNormal * cyskalyr::dot(relDisp, pushNormal);
                const float tangLen = cyskalyr::length(tangDisp);
                if (tangLen > 1e-12f) {
                    const float maxFric = (cyskalyr::min)(tangLen, settings_.friction * corrP);
                    corr -= tangDisp * (maxFric / tangLen);
                }
            }
            pt.position += corr;

            // Newton's third law: the position correction changes the particle momentum by m_p * corr / h
            // (its velocity is rebuilt as (x - x_prev) / h), so the dynamic body receives exactly the opposite
            // impulse, normal and friction parts included. No arbitrary scale or clamp: the impulse is bounded
            // by the penetration actually resolved this iteration.
            if (bodyInvMass > 0.0f) {
                const float pMass = 1.0f / pW;
                const cyskalyr::Vec3 reactImp = corr * (-pMass * invSubDt);
                world.applyImpulseAtPoint(cand.bodyId, reactImp, cyskalyr::toWorld(pt.position, origin_));
            }
        }
    }
}

void XpbdSoftBody::step(PhysicsWorld& world, float dt) {
    CYI_SCOPE("Cyphys/XPBD/step");
    if (!isTimestep(dt) || particles_.empty()) {
        return;
    }

    const uint32_t substeps = (std::max)(1u, settings_.substeps);
    const float h = dt / static_cast<float>(substeps);
    const float invH = 1.0f / h;
    const float invH2 = invH * invH;
    const cyskalyr::Vec3 gravity = world.gravity();
    const float damp = 1.0f / (1.0f + settings_.damping * h);

    distLambdas_.resize(constraints_.size());
    tetLambdas_.resize(tetConstraints_.size());
    attachLambdas_.resize(attachments_.size());
    updateSolveInvMasses(world);
    const float* w = solveInvMass_.data();

    for (uint32_t sub = 0; sub < substeps; ++sub) {
        // 1. Predict particle positions
        for (size_t pi = 0; pi < particles_.size(); ++pi) {
            auto& p = particles_[pi];
            p.prevPosition = p.position;
            if (w[pi] <= 0.0f) continue;
            p.velocity = (p.velocity + gravity * h) * damp;
            p.position += p.velocity * h;
        }

        // Apply hard body/bone pins immediately before constraint solving (they stay fixed during the solve)
        resolveAttachments(world, h, invH2, true);

        // Broad-phase the soft body once per substep: candidate rigid bodies are cached for all iterations.
        gatherContactCandidates(world, h);

        std::fill(distLambdas_.begin(), distLambdas_.end(), 0.0f);
        std::fill(tetLambdas_.begin(), tetLambdas_.end(), 0.0f);
        std::fill(attachLambdas_.begin(), attachLambdas_.end(), 0.0f);

        // 2. XPBD Constraint Iterations (Distance + Plasticity + 3D Tetrahedral Volume + Compliant Attachments + Contacts)
        for (uint32_t iter = 0; iter < settings_.constraintIterations; ++iter) {
            // 2a. Distance constraints (with optional permanent plastic yielding!)
            for (size_t ci = 0; ci < constraints_.size(); ++ci) {
                auto& c = constraints_[ci];
                auto& pA = particles_[c.i];
                auto& pB = particles_[c.j];
                const float wA = w[c.i];
                const float wB = w[c.j];
                const float wSum = wA + wB;
                if (wSum <= 1e-12f) continue;

                const cyskalyr::Vec3 delta = pB.position - pA.position;
                const float dist = cyskalyr::length(delta);
                if (dist <= 1e-12f) continue;

                // Optional plastic deformation: permanently shift restLength when strain exceeds plasticYieldStrain
                if (settings_.plasticYieldStrain > 0.0f && c.initialRestLength > 1e-12f) {
                    const float curStrain = (dist - c.restLength) / c.initialRestLength;
                    const float absStrain = cyskalyr::abs(curStrain);
                    if (absStrain > settings_.plasticYieldStrain) {
                        const float sign = (curStrain >= 0.0f) ? 1.0f : -1.0f;
                        const float excess = (absStrain - settings_.plasticYieldStrain) * sign;
                        const float creep = excess * cyskalyr::clamp(settings_.plasticCreepRate, 0.0f, 1.0f) * c.initialRestLength;
                        const float minL = c.initialRestLength * (cyskalyr::max)(1.0f - settings_.maxPlasticStrain, 0.1f);
                        const float maxL = c.initialRestLength * (1.0f + settings_.maxPlasticStrain);
                        c.restLength = cyskalyr::clamp(c.restLength + creep, minL, maxL);
                    }
                }

                const float C = dist - c.restLength;
                const float alphaTilde = c.compliance * invH2;
                const float dLambda = (-C - alphaTilde * distLambdas_[ci]) / (wSum + alphaTilde);
                distLambdas_[ci] += dLambda;

                const cyskalyr::Vec3 corr = delta * (dLambda / dist);
                pA.position -= corr * wA;
                pB.position += corr * wB;
            }

            // 2b. 3D Volumetric Tetrahedral Volume Conservation / Inflation constraints
            for (size_t ti = 0; ti < tetConstraints_.size(); ++ti) {
                const auto& tc = tetConstraints_[ti];
                auto& p0 = particles_[tc.i0];
                auto& p1 = particles_[tc.i1];
                auto& p2 = particles_[tc.i2];
                auto& p3 = particles_[tc.i3];

                const cyskalyr::Vec3 g0 = cyskalyr::cross(p3.position - p1.position, p2.position - p1.position) * (1.0f / 6.0f);
                const cyskalyr::Vec3 g1 = cyskalyr::cross(p2.position - p0.position, p3.position - p0.position) * (1.0f / 6.0f);
                const cyskalyr::Vec3 g2 = cyskalyr::cross(p3.position - p0.position, p1.position - p0.position) * (1.0f / 6.0f);
                const cyskalyr::Vec3 g3 = cyskalyr::cross(p1.position - p0.position, p2.position - p0.position) * (1.0f / 6.0f);

                const float w0 = w[tc.i0];
                const float w1 = w[tc.i1];
                const float w2 = w[tc.i2];
                const float w3 = w[tc.i3];
                const float wTot = w0 * cyskalyr::lengthSquared(g0)
                                 + w1 * cyskalyr::lengthSquared(g1)
                                 + w2 * cyskalyr::lengthSquared(g2)
                                 + w3 * cyskalyr::lengthSquared(g3);
                if (wTot <= 1e-12f) continue;

                const float vol = signedTetVolume(p0.position, p1.position, p2.position, p3.position);
                const float targetVol = tc.restVolume * (cyskalyr::max)(settings_.volumePressureScale, 0.1f);
                const float C = vol - targetVol;
                const float alphaTilde = tc.compliance * invH2;
                const float dLambda = (-C - alphaTilde * tetLambdas_[ti]) / (wTot + alphaTilde);
                tetLambdas_[ti] += dLambda;

                p0.position += g0 * (dLambda * w0);
                p1.position += g1 * (dLambda * w1);
                p2.position += g2 * (dLambda * w2);
                p3.position += g3 * (dLambda * w3);
            }

            // 2c. Compliant rigid-body / bone attachments (hard pins are fixed for the whole solve)
            resolveAttachments(world, h, invH2, false);

            // 2d. Bidirectional rigid-body contact projection + surface friction (hard-pinned particles have
            //     zero solve inverse mass and are skipped, so no re-pin pass is needed afterwards)
            resolveRigidBodyContacts(world, h);
        }

        // 3. Derive velocities from position deltas
        for (auto& p : particles_) {
            if (p.invMass <= 0.0f) {
                p.velocity = cyskalyr::Vec3::zero();
                continue;
            }
            p.velocity = (p.position - p.prevPosition) * invH;
        }
    }
}

bool XpbdSoftBody::refitSurfaceMesh(TriangleMeshShape& targetMesh) noexcept {
    CYI_SCOPE("Cyphys/XPBD/refitMesh");
    if (particles_.empty() || targetMesh.vertices().size() != particles_.size()) {
        return false;
    }
    if (refitScratch_.size() != particles_.size()) {
        refitScratch_.resize(particles_.size());
    }
    for (size_t i = 0; i < particles_.size(); ++i) {
        refitScratch_[i] = particles_[i].position;
    }
    return targetMesh.refitVertices(refitScratch_.data(), refitScratch_.size());
}

float XpbdSoftBody::currentTotalVolume() const noexcept {
    float total = 0.0f;
    for (const auto& tc : tetConstraints_) {
        total += signedTetVolume(
            particles_[tc.i0].position, particles_[tc.i1].position,
            particles_[tc.i2].position, particles_[tc.i3].position);
    }
    return total;
}

float XpbdSoftBody::restTotalVolume() const noexcept {
    float total = 0.0f;
    for (const auto& tc : tetConstraints_) {
        total += tc.restVolume;
    }
    return total;
}

float XpbdSoftBody::averagePlasticStrain() const noexcept {
    if (constraints_.empty()) return 0.0f;
    float sum = 0.0f;
    for (const auto& c : constraints_) {
        if (c.initialRestLength > 1e-12f) {
            sum += cyskalyr::abs(c.restLength - c.initialRestLength) / c.initialRestLength;
        }
    }
    return sum / static_cast<float>(constraints_.size());
}

bool XpbdSoftBody::allFinite() const noexcept {
    for (const auto& p : particles_) {
        if (!cyskalyr::isFinite(p.position) || !cyskalyr::isFinite(p.velocity)) return false;
    }
    return true;
}

namespace {

constexpr uint32_t kSoftBodyState = 0x54464F53u; // "SOFT"

} // namespace

void XpbdSoftBody::saveState(StateWriter& out) const {
    static_assert(sizeof(XpbdParticle) == 40 && sizeof(XpbdDistanceConstraint) == 20 && sizeof(XpbdTetrahedronConstraint) == 24
                      && sizeof(XpbdBodyAttachment) == 28,
                  "no padding in a saved state");
    out.begin(kSoftBodyState);
    out(origin_);
    out.list(particles_);
    out.list(constraints_);
    out.list(tetConstraints_);
    out.list(attachments_);
    out.list(surfaceIndices_);
}

Status XpbdSoftBody::restoreState(StateReader& in) {
    cyskalyr::DVec3 origin = cyskalyr::DVec3::zero();
    if (!in.begin(kSoftBodyState)) return in.status();
    in(origin);
    const auto particles = in.list<XpbdParticle>();
    const auto constraints = in.list<XpbdDistanceConstraint>();
    const auto tetrahedra = in.list<XpbdTetrahedronConstraint>();
    const auto attachments = in.list<XpbdBodyAttachment>();
    const auto surface = in.list<uint32_t>();
    if (!in.ok()) return in.status();

    bool good = cyskalyr::isFinite(origin);
    const size_t n = particles.count;
    for (size_t i = 0; good && i < n; ++i) {
        good = cyskalyr::isFinite(particles[i].position);
    }
    for (size_t i = 0; good && i < constraints.count; ++i) {
        const XpbdDistanceConstraint c = constraints[i];
        good = c.i < n && c.j < n;
    }
    for (size_t i = 0; good && i < tetrahedra.count; ++i) {
        const XpbdTetrahedronConstraint t = tetrahedra[i];
        good = t.i0 < n && t.i1 < n && t.i2 < n && t.i3 < n;
    }
    for (size_t i = 0; good && i < attachments.count; ++i) {
        good = attachments[i].particleIndex < n;
    }
    for (size_t i = 0; good && i < surface.count; ++i) {
        good = surface[i] < n;
    }
    if (!good) {
        in.fail();
        return in.status();
    }
    const auto take = [](const auto& from, auto& to) {
        to.resize(from.count);
        from.copyTo(to.data());
    };
    origin_ = origin;
    take(particles, particles_);
    take(constraints, constraints_);
    take(tetrahedra, tetConstraints_);
    take(attachments, attachments_);
    take(surface, surfaceIndices_);
    return in.status();
}

} // namespace cyphys
