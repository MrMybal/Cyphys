// Jolt Physics backend. Scene units are cm: Jolt works in metres, so lengths are scaled by 0.01 on
// the way in and 100 on the way out (densities by 1e6). The axes are kept: gravity points along
// -Z. Jolt capsules lie along their local Y axis, the scene's along local Z: a capsule body gets the
// rotation qFix (Y -> Z) appended, which readBodies removes again.
#include "Backend.h"
#include "MathUtil.h"

#include <Jolt/Jolt.h>

#include <Jolt/Core/Factory.h>
#include <Jolt/Core/JobSystemThreadPool.h>
#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/GroupFilterTable.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/Shape/BoxShape.h>
#include <Jolt/Physics/Collision/Shape/CapsuleShape.h>
#include <Jolt/Physics/Collision/Shape/ConvexHullShape.h>
#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/SphereShape.h>
#include <Jolt/Physics/Constraints/FixedConstraint.h>
#include <Jolt/Physics/Constraints/HingeConstraint.h>
#include <Jolt/Physics/Constraints/PointConstraint.h>
#include <Jolt/Physics/Constraints/SwingTwistConstraint.h>
#include <Jolt/Physics/PhysicsSettings.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <Jolt/RegisterTypes.h>

#include <cstdarg>
#include <cstdio>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>

#ifndef COMPARE_JOLT_TAG
#define COMPARE_JOLT_TAG "unknown"
#endif

namespace cmp {
namespace {

constexpr double kToM = 0.01;
constexpr double kToCm = 100.0;

namespace Layers {
constexpr JPH::ObjectLayer NonMoving = 0;
constexpr JPH::ObjectLayer Moving = 1;
} // namespace Layers
namespace BPLayers {
constexpr JPH::BroadPhaseLayer NonMoving(0);
constexpr JPH::BroadPhaseLayer Moving(1);
} // namespace BPLayers

class ObjectLayerPairFilterImpl final : public JPH::ObjectLayerPairFilter {
public:
    bool ShouldCollide(JPH::ObjectLayer a, JPH::ObjectLayer b) const override {
        return a == Layers::Moving || b == Layers::Moving;
    }
};

class BPLayerInterfaceImpl final : public JPH::BroadPhaseLayerInterface {
public:
    JPH::uint GetNumBroadPhaseLayers() const override { return 2; }
    JPH::BroadPhaseLayer GetBroadPhaseLayer(JPH::ObjectLayer layer) const override {
        return layer == Layers::NonMoving ? BPLayers::NonMoving : BPLayers::Moving;
    }
#if defined(JPH_EXTERNAL_PROFILE) || defined(JPH_PROFILE_ENABLED)
    const char* GetBroadPhaseLayerName(JPH::BroadPhaseLayer layer) const override {
        return layer == BPLayers::NonMoving ? "NonMoving" : "Moving";
    }
#endif
};

class ObjectVsBroadPhaseLayerFilterImpl final : public JPH::ObjectVsBroadPhaseLayerFilter {
public:
    bool ShouldCollide(JPH::ObjectLayer layer, JPH::BroadPhaseLayer bp) const override {
        return layer == Layers::Moving || bp == BPLayers::Moving;
    }
};

void traceImpl(const char* fmt, ...) {
    va_list list;
    va_start(list, fmt);
    std::vfprintf(stderr, fmt, list);
    va_end(list);
    std::fputc('\n', stderr);
}

void initJoltOnce() {
    static std::once_flag once;
    std::call_once(once, [] {
        JPH::RegisterDefaultAllocator();
        JPH::Trace = traceImpl;
        JPH::Factory::sInstance = new JPH::Factory();
        JPH::RegisterTypes();
    });
}

JPH::Vec3 m3(const Vec3f& v) {
    return JPH::Vec3(static_cast<float>(v.x * kToM), static_cast<float>(v.y * kToM), static_cast<float>(v.z * kToM));
}
JPH::RVec3 rm3(const Vec3d& v) {
    return JPH::RVec3(static_cast<JPH::Real>(v.x * kToM), static_cast<JPH::Real>(v.y * kToM),
                      static_cast<JPH::Real>(v.z * kToM));
}
JPH::Vec3 unit3(const Vec3f& v) { return JPH::Vec3(v.x, v.y, v.z); }
JPH::Quat jq(const Q& q) {
    return JPH::Quat(static_cast<float>(q.x), static_cast<float>(q.y), static_cast<float>(q.z), static_cast<float>(q.w))
        .Normalized();
}

const Q kCapsuleFix = qaxisAngle({1.0, 0.0, 0.0}, 0.5 * 3.14159265358979323846); // local Y -> local Z

class JoltBackend final : public Backend {
public:
    bool configure(const EngineOptions& options, std::string& error) {
        try {
            for (const auto& [key, value] : options) {
                if (key == "velocitySteps") settings_.mNumVelocitySteps = static_cast<JPH::uint>(std::stoul(value));
                else if (key == "positionSteps") settings_.mNumPositionSteps = static_cast<JPH::uint>(std::stoul(value));
                else if (key == "collisionSteps") collisionSteps_ = std::stoi(value);
                else if (key == "sleep") settings_.mAllowSleeping = value != "0" && value != "false";
                else {
                    error = "unknown option jolt." + key + " (velocitySteps, positionSteps, collisionSteps, sleep)";
                    return false;
                }
            }
        } catch (const std::exception&) {
            error = "invalid value for a jolt option";
            return false;
        }
        if (collisionSteps_ < 1) {
            error = "jolt.collisionSteps must be >= 1";
            return false;
        }
        return true;
    }

    std::string name() const override {
#ifdef JPH_DOUBLE_PRECISION
        return "jolt-dp";
#else
        return "jolt";
#endif
    }

    std::string description() const override {
        std::ostringstream s;
        s << "Jolt " << COMPARE_JOLT_TAG << " (sequential impulses, "
#ifdef JPH_DOUBLE_PRECISION
          << "f64 positions, "
#else
          << "f32 positions, "
#endif
#if COMPARE_JOLT_AVX2
          << "AVX2/FMA, "
#else
          << "SSE4.2, "
#endif
#ifdef JPH_CROSS_PLATFORM_DETERMINISTIC
          << "cross-platform deterministic"
#else
          << "default floating point"
#endif
          << ")";
        return s.str();
    }

    std::string settings() const override {
        std::ostringstream s;
        s << "velocitySteps=" << settings_.mNumVelocitySteps << " positionSteps=" << settings_.mNumPositionSteps
          << " collisionSteps=" << collisionSteps_ << " sleep=" << (settings_.mAllowSleeping ? "on" : "off");
        return s.str();
    }

    bool build(const Scene& scene, int threads, std::string& error) override {
        clear();
        initJoltOnce();
        const size_t bodyCount = scene.bodies.size();
        // Preallocated once (it shows in the memory column); Jolt's samples use 10 to 32 MB, a falling
        // block of 10,000 bodies needs more.
        const size_t tempBytes = std::max<size_t>(128u << 20, bodyCount * 24576 + scene.joints.size() * 4096);
        temp_ = std::make_unique<JPH::TempAllocatorImpl>(static_cast<JPH::uint>(tempBytes));
        jobs_ = std::make_unique<JPH::JobSystemThreadPool>(JPH::cMaxPhysicsJobs, JPH::cMaxPhysicsBarriers, threads - 1);
        system_ = std::make_unique<JPH::PhysicsSystem>();
        const auto maxPairs = static_cast<JPH::uint>(std::max<size_t>(65536, bodyCount * 16));
        system_->Init(static_cast<JPH::uint>(bodyCount + 16), 0, maxPairs, maxPairs, bpInterface_, objVsBp_, objPair_);
        system_->SetPhysicsSettings(settings_);
        system_->SetGravity(m3(scene.gravity));

        // One shape per (scene shape, density): Jolt keeps the density in the shape.
        std::map<std::pair<uint32_t, float>, JPH::RefConst<JPH::Shape>> shapes;
        auto makeShape = [&](uint32_t index, float densityKgCm3) -> JPH::RefConst<JPH::Shape> {
            const auto key = std::make_pair(index, densityKgCm3);
            if (auto it = shapes.find(key); it != shapes.end()) return it->second;
            const auto& sh = scene.shapes[index];
            const float density = densityKgCm3 * 1.0e6f; // kg/cm^3 -> kg/m^3
            JPH::ShapeSettings::ShapeResult result;
            switch (sh.kind) {
            case ShapeKind::Box: {
                JPH::BoxShapeSettings s(m3(sh.halfExtents));
                s.SetDensity(density);
                result = s.Create();
                break;
            }
            case ShapeKind::Sphere: {
                JPH::SphereShapeSettings s(static_cast<float>(sh.radius * kToM));
                s.SetDensity(density);
                result = s.Create();
                break;
            }
            case ShapeKind::Capsule: {
                JPH::CapsuleShapeSettings s(static_cast<float>(sh.halfHeight * kToM), static_cast<float>(sh.radius * kToM));
                s.SetDensity(density);
                result = s.Create();
                break;
            }
            case ShapeKind::ConvexHull: {
                JPH::Array<JPH::Vec3> points;
                for (const auto& p : sh.points) points.push_back(m3(p));
                JPH::ConvexHullShapeSettings s(points);
                s.SetDensity(density);
                result = s.Create();
                break;
            }
            case ShapeKind::TriangleMesh: {
                JPH::VertexList vertices;
                for (const auto& v : sh.vertices) {
                    vertices.push_back(JPH::Float3(static_cast<float>(v.x * kToM), static_cast<float>(v.y * kToM),
                                                   static_cast<float>(v.z * kToM)));
                }
                JPH::IndexedTriangleList triangles;
                for (size_t t = 0; t + 2 < sh.indices.size(); t += 3) {
                    triangles.push_back(JPH::IndexedTriangle(sh.indices[t], sh.indices[t + 1], sh.indices[t + 2]));
                }
                JPH::MeshShapeSettings s(std::move(vertices), std::move(triangles));
                result = s.Create();
                break;
            }
            }
            if (result.HasError()) {
                error = std::string("Jolt shape creation failed: ") + result.GetError().c_str();
                return nullptr;
            }
            shapes.emplace(key, result.Get());
            return result.Get();
        };

        // Ragdoll collision groups: one GroupFilterTable per group, with its joint pairs disabled.
        std::map<uint32_t, std::vector<uint32_t>> groupMembers; // group -> body indices
        std::vector<JPH::CollisionGroup::SubGroupID> subGroup(bodyCount, 0);
        for (uint32_t i = 0; i < bodyCount; ++i) {
            const uint32_t g = scene.bodies[i].group;
            if (g == 0) continue;
            auto& members = groupMembers[g];
            subGroup[i] = static_cast<JPH::CollisionGroup::SubGroupID>(members.size());
            members.push_back(i);
        }
        std::map<uint32_t, JPH::Ref<JPH::GroupFilterTable>> tables;
        for (const auto& [g, members] : groupMembers) {
            tables[g] = new JPH::GroupFilterTable(static_cast<JPH::uint>(members.size()));
        }
        for (const auto& j : scene.joints) {
            const uint32_t ga = scene.bodies[j.bodyA].group;
            if (j.collideConnected || ga == 0 || ga != scene.bodies[j.bodyB].group) continue;
            tables[ga]->DisableCollision(subGroup[j.bodyA], subGroup[j.bodyB]);
        }

        JPH::BodyInterface& bi = system_->GetBodyInterfaceNoLock();
        ids_.reserve(bodyCount);
        capsule_.assign(bodyCount, false);
        for (uint32_t i = 0; i < bodyCount; ++i) {
            const auto& b = scene.bodies[i];
            auto shape = makeShape(b.shape, b.density);
            if (!shape) return false;
            const bool isCapsule = scene.shapes[b.shape].kind == ShapeKind::Capsule;
            capsule_[i] = isCapsule;
            Q rot = toQ(b.rotation);
            if (isCapsule) rot = qmul(rot, kCapsuleFix);
            const bool moving = b.motion != Motion::Static;
            JPH::BodyCreationSettings s(shape, rm3(b.position), jq(rot),
                                        b.motion == Motion::Static      ? JPH::EMotionType::Static
                                        : b.motion == Motion::Kinematic ? JPH::EMotionType::Kinematic
                                                                        : JPH::EMotionType::Dynamic,
                                        moving ? Layers::Moving : Layers::NonMoving);
            s.mLinearVelocity = m3(b.linearVelocity);
            s.mAngularVelocity = unit3(b.angularVelocity);
            s.mFriction = b.friction;
            s.mRestitution = b.restitution;
            s.mLinearDamping = b.linearDamping;
            s.mAngularDamping = b.angularDamping;
            s.mAllowSleeping = b.allowSleep;
            s.mMotionQuality = b.ccd ? JPH::EMotionQuality::LinearCast : JPH::EMotionQuality::Discrete;
            if (b.group != 0) s.mCollisionGroup = JPH::CollisionGroup(tables[b.group], b.group, subGroup[i]);
            JPH::Body* body = bi.CreateBody(s);
            if (!body) {
                error = "Jolt ran out of bodies";
                return false;
            }
            ids_.push_back(body->GetID());
            bi.AddBody(body->GetID(), moving ? JPH::EActivation::Activate : JPH::EActivation::DontActivate);
        }
        system_->OptimizeBroadPhase();

        const auto& locks = system_->GetBodyLockInterfaceNoLock();
        for (const auto& j : scene.joints) {
            JPH::Body* a = locks.TryGetBody(ids_[j.bodyA]);
            JPH::Body* b = locks.TryGetBody(ids_[j.bodyB]);
            const JPH::RVec3 anchor = rm3(j.anchor);
            const JPH::Vec3 axis = unit3(j.axis);
            const JPH::Vec3 normal = unit3(j.normal);
            JPH::Ref<JPH::TwoBodyConstraintSettings> settings;
            switch (j.kind) {
            case JointKind::Point: {
                auto* s = new JPH::PointConstraintSettings();
                s->mSpace = JPH::EConstraintSpace::WorldSpace;
                s->mPoint1 = s->mPoint2 = anchor;
                settings = s;
                break;
            }
            case JointKind::Hinge: {
                auto* s = new JPH::HingeConstraintSettings();
                s->mSpace = JPH::EConstraintSpace::WorldSpace;
                s->mPoint1 = s->mPoint2 = anchor;
                s->mHingeAxis1 = s->mHingeAxis2 = axis;
                s->mNormalAxis1 = s->mNormalAxis2 = normal;
                if (j.limited) {
                    s->mLimitsMin = j.lower;
                    s->mLimitsMax = j.upper;
                }
                settings = s;
                break;
            }
            case JointKind::Fixed: {
                auto* s = new JPH::FixedConstraintSettings();
                s->mSpace = JPH::EConstraintSpace::WorldSpace;
                s->mAutoDetectPoint = true;
                settings = s;
                break;
            }
            case JointKind::ConeTwist: {
                auto* s = new JPH::SwingTwistConstraintSettings();
                s->mSpace = JPH::EConstraintSpace::WorldSpace;
                s->mPosition1 = s->mPosition2 = anchor;
                s->mTwistAxis1 = s->mTwistAxis2 = axis;
                s->mPlaneAxis1 = s->mPlaneAxis2 = normal;
                s->mNormalHalfConeAngle = j.swing;
                s->mPlaneHalfConeAngle = j.swing;
                s->mTwistMinAngle = j.twistLower;
                s->mTwistMaxAngle = j.twistUpper;
                settings = s;
                break;
            }
            }
            system_->AddConstraint(settings->Create(*a, *b));
        }
        return true;
    }

    void step(float dt) override { system_->Update(dt, collisionSteps_, temp_.get(), jobs_.get()); }

    void readBodies(std::vector<BodyState>& out) const override {
        const JPH::BodyInterface& bi = system_->GetBodyInterfaceNoLock();
        out.resize(ids_.size());
        for (size_t i = 0; i < ids_.size(); ++i) {
            JPH::RVec3 p;
            JPH::Quat q;
            bi.GetPositionAndRotation(ids_[i], p, q);
            const JPH::Vec3 v = bi.GetLinearVelocity(ids_[i]);
            const JPH::Vec3 w = bi.GetAngularVelocity(ids_[i]);
            Q rot{q.GetX(), q.GetY(), q.GetZ(), q.GetW()};
            if (capsule_[i]) rot = qnormalize(qmul(rot, qconj(kCapsuleFix)));
            auto& s = out[i];
            s.position = {static_cast<double>(p.GetX()) * kToCm, static_cast<double>(p.GetY()) * kToCm,
                          static_cast<double>(p.GetZ()) * kToCm};
            s.rotation = toQf(rot);
            s.linearVelocity = {static_cast<float>(v.GetX() * kToCm), static_cast<float>(v.GetY() * kToCm),
                                static_cast<float>(v.GetZ() * kToCm)};
            s.angularVelocity = {w.GetX(), w.GetY(), w.GetZ()};
            s.sleeping = !bi.IsActive(ids_[i]);
        }
    }

    RayStats castRays(const std::vector<RayDesc>& rays) override {
        RayStats stats;
        const auto& query = system_->GetNarrowPhaseQuery();
        for (const auto& r : rays) {
            const JPH::RRayCast ray{rm3(r.origin), unit3(r.direction) * static_cast<float>(r.maxDistance * kToM)};
            JPH::RayCastResult hit;
            if (query.CastRay(ray, hit)) {
                ++stats.hits;
                stats.distanceSum += static_cast<double>(hit.mFraction) * r.maxDistance;
            }
        }
        return stats;
    }

    void clear() override {
        if (system_) {
            JPH::BodyInterface& bi = system_->GetBodyInterfaceNoLock();
            for (const auto& c : system_->GetConstraints()) system_->RemoveConstraint(c);
            if (!ids_.empty()) {
                bi.RemoveBodies(ids_.data(), static_cast<int>(ids_.size()));
                bi.DestroyBodies(ids_.data(), static_cast<int>(ids_.size()));
            }
        }
        ids_.clear();
        capsule_.clear();
        system_.reset();
        jobs_.reset();
        temp_.reset();
    }

    ~JoltBackend() override { clear(); }

private:
    JPH::PhysicsSettings settings_{};
    int collisionSteps_ = 1;
    BPLayerInterfaceImpl bpInterface_;
    ObjectVsBroadPhaseLayerFilterImpl objVsBp_;
    ObjectLayerPairFilterImpl objPair_;
    std::unique_ptr<JPH::TempAllocatorImpl> temp_;
    std::unique_ptr<JPH::JobSystemThreadPool> jobs_;
    std::unique_ptr<JPH::PhysicsSystem> system_;
    std::vector<JPH::BodyID> ids_;
    std::vector<bool> capsule_;
};

} // namespace

std::unique_ptr<Backend> makeJoltBackend(const EngineOptions& options, std::string& error) {
    auto b = std::make_unique<JoltBackend>();
    if (!b->configure(options, error)) return nullptr;
    return b;
}

} // namespace cmp
