#include "cyphys/systems/XpbdSoftBody.h"
#include "cyphys/collision/Primitives.h"

#include <algorithm>
#include <cmath>

namespace cyphys {

XpbdSoftBody::XpbdSoftBody(const WorldPos& origin, const XpbdSettings& settings)
    : frame_{origin}, settings_(settings) {}

uint32_t XpbdSoftBody::addParticle(const Vec3& localPos, float mass) {
    XpbdParticle p{};
    p.position = localPos;
    p.prevPosition = localPos;
    p.velocity = Vec3::zero();
    p.invMass = (mass > math::kSmallEpsilon) ? (1.0f / mass) : 0.0f;
    const uint32_t id = static_cast<uint32_t>(particles_.size());
    particles_.push_back(p);
    return id;
}

void XpbdSoftBody::addDistanceConstraint(uint32_t i, uint32_t j, float restLength, float compliance) {
    if (i >= particles_.size() || j >= particles_.size() || i == j) return;
    constraints_.push_back(XpbdDistanceConstraint{i, j, math::max(restLength, 1e-4f), math::max(compliance, 0.0f)});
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
    if (cols < 2 || rows < 2) return;

    for (uint32_t r = 0; r < rows; ++r) {
        for (uint32_t c = 0; c < cols; ++c) {
            const bool pinned = pinTopRow && (r == 0);
            const Vec3 pos{
                static_cast<float>(c) * spacing,
                0.0f,
                static_cast<float>(r) * spacing,
            };
            addParticle(pos, pinned ? 0.0f : massPerParticle);
        }
    }

    auto idx = [cols](uint32_t c, uint32_t r) { return r * cols + c; };
    const float diag = spacing * std::sqrt(2.0f);

    for (uint32_t r = 0; r < rows; ++r) {
        for (uint32_t c = 0; c < cols; ++c) {
            // Structural stretch constraints
            if (c + 1 < cols) addDistanceConstraint(idx(c, r), idx(c + 1, r), spacing, stretchCompliance);
            if (r + 1 < rows) addDistanceConstraint(idx(c, r), idx(c, r + 1), spacing, stretchCompliance);
            // Shear constraints
            if (c + 1 < cols && r + 1 < rows) {
                addDistanceConstraint(idx(c, r), idx(c + 1, r + 1), diag, stretchCompliance);
                addDistanceConstraint(idx(c + 1, r), idx(c, r + 1), diag, stretchCompliance);
            }
            // Bending constraints (2-hop)
            if (c + 2 < cols) addDistanceConstraint(idx(c, r), idx(c + 2, r), 2.0f * spacing, bendCompliance);
            if (r + 2 < rows) addDistanceConstraint(idx(c, r), idx(c, r + 2), 2.0f * spacing, bendCompliance);
        }
    }
}

void XpbdSoftBody::buildRope(
    const Vec3& localStart,
    const Vec3& localEnd,
    uint32_t segments,
    float massPerParticle,
    float compliance,
    bool pinStart) {
    particles_.clear();
    constraints_.clear();
    if (segments == 0) return;

    const float totalLen = (localEnd - localStart).length();
    const float segLen = math::max(totalLen / static_cast<float>(segments), 1e-4f);
    for (uint32_t i = 0; i <= segments; ++i) {
        const float t = static_cast<float>(i) / static_cast<float>(segments);
        const Vec3 p = localStart + (localEnd - localStart) * t;
        addParticle(p, (pinStart && i == 0) ? 0.0f : massPerParticle);
        if (i > 0) {
            addDistanceConstraint(i - 1, i, segLen, compliance);
        }
    }
}

void XpbdSoftBody::resolveRigidBodyContacts(PhysicsWorld& world, float subDt) {
    if (!settings_.coupleWithRigidBodies || particles_.empty()) return;

    auto& bodies = world.bodies();
    const uint32_t nBodies = bodies.slotCount();
    const float pRad = settings_.particleRadius;

    for (uint32_t bi = 0; bi < nBodies; ++bi) {
        if (!bodies.alive[bi] || !bodies.shapes[bi]) continue;
        const Shape& shape = *bodies.shapes[bi];
        const ShapeType st = shape.type();
        if (st != ShapeType::Sphere && st != ShapeType::Box) continue;

        const Transform bodyLocalTf{frame_.toLocal(bodies.positionAt(bi)), bodies.rotationAt(bi)};
        const Aabb3f bodyBox = shape.localBounds().transformed(bodyLocalTf).expanded(pRad);
        const float bodyInvMass = bodies.invMass[bi];

        for (auto& pt : particles_) {
            if (pt.invMass <= 0.0f) continue;
            if (!bodyBox.contains(pt.position)) continue;

            Vec3 pushNormal = Vec3::unitY();
            float pen = 0.0f;

            if (st == ShapeType::Sphere) {
                const float r = static_cast<const SphereShape&>(shape).radius() + pRad;
                const Vec3 d = pt.position - bodyLocalTf.position;
                const float dSq = d.lengthSq();
                if (dSq >= r * r) continue;
                const float dist = std::sqrt(dSq);
                pushNormal = (dist > math::kEpsilon) ? (d * (1.0f / dist)) : Vec3::unitY();
                pen = r - dist;
            } else if (st == ShapeType::Box) {
                const Vec3 he = static_cast<const BoxShape&>(shape).halfExtents();
                const Vec3 pInBox = bodyLocalTf.inverseTransformPoint(pt.position);
                const Vec3 clamped = clampVec(pInBox, -he, he);
                const Vec3 diff = pInBox - clamped;
                const float dSq = diff.lengthSq();
                if (dSq >= pRad * pRad) continue;

                Vec3 localN;
                if (dSq > math::kSmallEpsilon) {
                    const float dist = std::sqrt(dSq);
                    localN = diff * (1.0f / dist);
                    pen = pRad - dist;
                } else {
                    float minD = he.x - math::abs(pInBox.x);
                    int ax = 0;
                    if (he.y - math::abs(pInBox.y) < minD) { minD = he.y - math::abs(pInBox.y); ax = 1; }
                    if (he.z - math::abs(pInBox.z) < minD) { minD = he.z - math::abs(pInBox.z); ax = 2; }
                    localN = Vec3::zero();
                    localN[ax] = (pInBox[ax] >= 0.0f) ? 1.0f : -1.0f;
                    pen = minD + pRad;
                }
                pushNormal = bodyLocalTf.transformDir(localN).normalized(Vec3::unitY());
            }

            if (pen <= 0.0f) continue;

            const float wSum = pt.invMass + bodyInvMass;
            if (wSum <= math::kSmallEpsilon) continue;
            const float corrP = pen * (pt.invMass / wSum);
            pt.position += pushNormal * corrP;

            // Bidirectional reaction impulse back onto dynamic rigid body!
            if (bodyInvMass > 0.0f) {
                const float pMass = 1.0f / pt.invMass;
                const float impMag = (pen / subDt) * (1.0f / wSum) * 0.5f;
                const Vec3 reactImp = -pushNormal * math::min(impMag, pMass * 20.0f);
                world.applyImpulseAtPoint(bodies.idAt(bi), reactImp, frame_.toWorld(pt.position));
            }
        }
    }
}

void XpbdSoftBody::step(PhysicsWorld& world, float dt) {
    if (dt <= math::kSmallEpsilon || particles_.empty()) {
        return;
    }

    const uint32_t substeps = (std::max)(1u, settings_.substeps);
    const float h = dt / static_cast<float>(substeps);
    const float invH = 1.0f / h;
    const float invH2 = invH * invH;
    const Vec3 gravity = world.gravity();
    const float damp = 1.0f / (1.0f + settings_.damping * h);

    lambdas_.resize(constraints_.size());

    for (uint32_t sub = 0; sub < substeps; ++sub) {
        // 1. Predict positions
        for (auto& p : particles_) {
            p.prevPosition = p.position;
            if (p.invMass <= 0.0f) continue;
            p.velocity = (p.velocity + gravity * h) * damp;
            p.position += p.velocity * h;
        }

        std::fill(lambdas_.begin(), lambdas_.end(), 0.0f);

        // 2. XPBD distance constraints
        for (uint32_t iter = 0; iter < settings_.constraintIterations; ++iter) {
            for (size_t ci = 0; ci < constraints_.size(); ++ci) {
                const auto& c = constraints_[ci];
                auto& pA = particles_[c.i];
                auto& pB = particles_[c.j];
                const float wSum = pA.invMass + pB.invMass;
                if (wSum <= math::kSmallEpsilon) continue;

                const Vec3 delta = pB.position - pA.position;
                const float dist = delta.length();
                if (dist <= math::kSmallEpsilon) continue;

                const float C = dist - c.restLength;
                const float alphaTilde = c.compliance * invH2;
                const float dLambda = (-C - alphaTilde * lambdas_[ci]) / (wSum + alphaTilde);
                lambdas_[ci] += dLambda;

                const Vec3 corr = delta * (dLambda / dist);
                pA.position -= corr * pA.invMass;
                pB.position += corr * pB.invMass;
            }

            // 3. Bidirectional rigid-body contact projection
            resolveRigidBodyContacts(world, h);
        }

        // 4. Derive velocities from position deltas
        for (auto& p : particles_) {
            if (p.invMass <= 0.0f) {
                p.velocity = Vec3::zero();
                continue;
            }
            p.velocity = (p.position - p.prevPosition) * invH;
        }
    }
}

bool XpbdSoftBody::allFinite() const noexcept {
    for (const auto& p : particles_) {
        if (!p.position.isFinite() || !p.velocity.isFinite()) return false;
    }
    return true;
}

} // namespace cyphys
