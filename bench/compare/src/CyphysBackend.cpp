// Cyphys backend: the scene's units and frame are Cyphys' own, so nothing is converted.
#include "Backend.h"
#include "MathUtil.h"

#include "cyphys/Cyphys.h"

#include <memory>
#include <sstream>

namespace cmp {
namespace {

cyskalyr::Vec3 v3(const Vec3f& v) { return {v.x, v.y, v.z}; }
cyskalyr::Vec3 v3(const Vec3d& v) {
    return {static_cast<float>(v.x), static_cast<float>(v.y), static_cast<float>(v.z)};
}
cyskalyr::DVec3 dv3(const Vec3d& v) { return {v.x, v.y, v.z}; }
cyskalyr::Quat q4(const Q& q) {
    return {static_cast<float>(q.x), static_cast<float>(q.y), static_cast<float>(q.z), static_cast<float>(q.w)};
}

bool parseBackend(const std::string& s, cyphys::CpuBackend& out) {
    if (s == "auto") out = cyphys::CpuBackend::automatic;
    else if (s == "scalar") out = cyphys::CpuBackend::scalar;
    else if (s == "sse2") out = cyphys::CpuBackend::sse2;
    else if (s == "avx2") out = cyphys::CpuBackend::avx2;
    else if (s == "avx512") out = cyphys::CpuBackend::avx512;
    else return false;
    return true;
}

class CyphysBackend final : public Backend {
public:
    bool configure(const EngineOptions& options, std::string& error) {
        try {
            for (const auto& [key, value] : options) {
                if (key == "substeps") solver_.substeps = static_cast<uint32_t>(std::stoul(value));
                else if (key == "velocityIterations") solver_.velocityIterations = static_cast<uint32_t>(std::stoul(value));
                else if (key == "relaxationIterations") solver_.relaxationIterations = static_cast<uint32_t>(std::stoul(value));
                else if (key == "contactHertz") solver_.contactHertz = std::stof(value);
                else if (key == "allowedPenetration") solver_.allowedPenetration = std::stof(value);
                else if (key == "parallelIslandMinConstraints") solver_.parallelIslandMinConstraints = static_cast<uint32_t>(std::stoul(value));
                else if (key == "jointHertz") jointHertz_ = std::stof(value);
                else if (key == "sleep") allowSleep_ = value != "0" && value != "false";
                else if (key == "simd") {
                    if (!parseBackend(value, simd_)) {
                        error = "cyphys.simd must be auto, scalar, sse2, avx2 or avx512";
                        return false;
                    }
                } else {
                    error = "unknown option cyphys." + key +
                            " (substeps, velocityIterations, relaxationIterations, contactHertz, allowedPenetration, parallelIslandMinConstraints, jointHertz, sleep, simd)";
                    return false;
                }
            }
        } catch (const std::exception&) {
            error = "invalid value for a cyphys option";
            return false;
        }
        return true;
    }

    std::string name() const override { return "cyphys"; }

    std::string description() const override {
        std::ostringstream s;
        s << "Cyphys " << cyphys::versionString() << " (TGS Soft, f64 positions, deterministic="
          << (CYPHYS_DETERMINISTIC ? "on" : "off, cyskalyr::fast") << ", SIMD "
          << cyphys::backendName(simd_ == cyphys::CpuBackend::automatic ? cyphys::resolveBackend() : simd_) << ")";
        return s.str();
    }

    std::string settings() const override {
        std::ostringstream s;
        s << "substeps=" << solver_.substeps << " velocityIterations=" << solver_.velocityIterations
          << " relaxationIterations=" << solver_.relaxationIterations << " contactHertz=" << solver_.contactHertz << " allowedPenetration=" << solver_.allowedPenetration
          << " parallelIslandMinConstraints=" << solver_.parallelIslandMinConstraints
          << " jointHertz=" << (jointHertz_ >= 0.0f ? jointHertz_ : cyphys::JointDesc{}.stiffnessHertz) << " sleep=" << (allowSleep_ ? "on" : "off");
        return s.str();
    }

    bool build(const Scene& scene, int threads, std::string& error) override {
        clear();
        pool_ = std::make_unique<cyphys::WorkStealingJobSystem>(static_cast<size_t>(threads));
        cyphys::PhysicsWorldConfig cfg;
        cfg.gravity = v3(scene.gravity);
        cfg.solver = solver_;
        cfg.jobSystem = pool_.get();
        cfg.simdBackend = simd_;
        cfg.initialBodyCapacity = scene.bodies.size() + 16;
        cfg.frameAllocatorBytes = std::max<size_t>(8u << 20, scene.bodies.size() * 4096 + scene.joints.size() * 2048);
        world_ = std::make_unique<cyphys::PhysicsWorld>(cfg);
        joints_ = std::make_unique<cyphys::JointManager>(*world_);

        std::vector<std::shared_ptr<const cyphys::Shape>> shapes;
        shapes.reserve(scene.shapes.size());
        for (const auto& sh : scene.shapes) {
            switch (sh.kind) {
            case ShapeKind::Box: shapes.push_back(std::make_shared<cyphys::BoxShape>(v3(sh.halfExtents))); break;
            case ShapeKind::Sphere: shapes.push_back(std::make_shared<cyphys::SphereShape>(sh.radius)); break;
            case ShapeKind::Capsule:
                shapes.push_back(std::make_shared<cyphys::CapsuleShape>(sh.radius, sh.halfHeight));
                break;
            case ShapeKind::ConvexHull: {
                std::vector<cyskalyr::Vec3> points;
                for (const auto& p : sh.points) points.push_back(v3(p));
                auto hull = cyphys::cook::cookConvexHull(points);
                if (!hull.ok()) {
                    error = "convex hull cooking failed";
                    return false;
                }
                shapes.push_back(hull.value);
                break;
            }
            case ShapeKind::TriangleMesh: {
                cyphys::cook::MeshInput input;
                for (const auto& v : sh.vertices) input.vertices.push_back(v3(v));
                input.indices = sh.indices;
                auto mesh = cyphys::cook::cookTriangleMesh(input);
                if (!mesh.ok()) {
                    error = "triangle mesh cooking failed";
                    return false;
                }
                shapes.push_back(mesh.value);
                break;
            }
            }
        }

        ids_.reserve(scene.bodies.size());
        for (const auto& b : scene.bodies) {
            cyphys::BodyDesc d;
            d.motionType = b.motion == Motion::Static      ? cyphys::MotionType::Static
                           : b.motion == Motion::Kinematic ? cyphys::MotionType::Kinematic
                                                           : cyphys::MotionType::Dynamic;
            d.transform.translation = dv3(b.position);
            d.transform.rotation = q4(toQ(b.rotation));
            d.linearVelocity = v3(b.linearVelocity);
            d.angularVelocity = v3(b.angularVelocity);
            d.shape = shapes[b.shape];
            d.material.friction = b.friction;
            d.material.restitution = b.restitution;
            d.material.density = b.density;
            d.linearDamping = b.linearDamping;
            d.angularDamping = b.angularDamping;
            d.enableCcd = b.ccd;
            d.allowSleep = allowSleep_ && b.allowSleep;
            ids_.push_back(world_->createBody(d));
        }

        for (const auto& j : scene.joints) {
            cyphys::JointDesc d;
            switch (j.kind) {
            case JointKind::Point: d.type = cyphys::JointType::Point; break;
            case JointKind::Hinge: d.type = cyphys::JointType::Hinge; break;
            case JointKind::Fixed: d.type = cyphys::JointType::Fixed; break;
            case JointKind::ConeTwist: d.type = cyphys::JointType::ConeTwist; break;
            }
            d.bodyA = ids_[j.bodyA];
            d.bodyB = ids_[j.bodyB];
            // Joint frame in world space (local X = axis, local Y = normal), then in each body's frame.
            const Q frame = qfromBasis(toD(j.axis), toD(j.normal));
            const auto& A = scene.bodies[j.bodyA];
            const auto& B = scene.bodies[j.bodyB];
            const Q qa = toQ(A.rotation), qb = toQ(B.rotation);
            d.localFrameA.rotation = q4(qnormalize(qmul(qconj(qa), frame)));
            d.localFrameA.translation = v3(qrotate(qconj(qa), sub(j.anchor, A.position)));
            d.localFrameB.rotation = q4(qnormalize(qmul(qconj(qb), frame)));
            d.localFrameB.translation = v3(qrotate(qconj(qb), sub(j.anchor, B.position)));
            d.collideConnected = j.collideConnected;
            if (jointHertz_ >= 0.0f) d.stiffnessHertz = jointHertz_;
            if (j.kind == JointKind::Hinge) {
                d.enableLimits = j.limited;
                d.lowerLimit = j.lower;
                d.upperLimit = j.upper;
            } else if (j.kind == JointKind::ConeTwist) {
                d.swingLimitY = j.swing;
                d.swingLimitZ = j.swing;
                d.twistLowerLimit = j.twistLower;
                d.twistUpperLimit = j.twistUpper;
            }
            const auto id = joints_->createJoint(d);
            if (!joints_->isValid(id)) {
                error = "joint creation failed";
                return false;
            }
        }
        return true;
    }

    void step(float dt) override { world_->step(dt); }

    void readBodies(std::vector<BodyState>& out) const override {
        out.resize(ids_.size());
        for (size_t i = 0; i < ids_.size(); ++i) {
            const auto id = ids_[i];
            const auto tf = world_->getBodyTransform(id);
            const auto v = world_->getBodyLinearVelocity(id);
            const auto w = world_->getBodyAngularVelocity(id);
            auto& s = out[i];
            s.position = {tf.translation.x, tf.translation.y, tf.translation.z};
            s.rotation = {tf.rotation.x, tf.rotation.y, tf.rotation.z, tf.rotation.w};
            s.linearVelocity = {v.x, v.y, v.z};
            s.angularVelocity = {w.x, w.y, w.z};
            s.sleeping = world_->isBodySleeping(id);
        }
    }

    RayStats castRays(const std::vector<RayDesc>& rays) override {
        RayStats stats;
        cyphys::QueryFilter filter;
        filter.simdBackend = simd_;
        const auto& queries = world_->queries();
        for (const auto& r : rays) {
            cyphys::RaycastHit hit;
            if (queries.raycast(dv3(r.origin), v3(r.direction), r.maxDistance, filter, hit)) {
                ++stats.hits;
                stats.distanceSum += hit.distance;
            }
        }
        return stats;
    }

    void clear() override {
        joints_.reset();
        world_.reset();
        pool_.reset();
        ids_.clear();
    }

    ~CyphysBackend() override { clear(); }

private:
    cyphys::SolverSettings solver_{};
    cyphys::CpuBackend simd_ = cyphys::CpuBackend::automatic;
    float jointHertz_ = -1.0f; // < 0: JointDesc's default
    bool allowSleep_ = true;
    std::unique_ptr<cyphys::WorkStealingJobSystem> pool_;
    std::unique_ptr<cyphys::PhysicsWorld> world_;
    std::unique_ptr<cyphys::JointManager> joints_;
    std::vector<cyphys::BodyId> ids_;
};

} // namespace

std::unique_ptr<Backend> makeCyphysBackend(const EngineOptions& options, std::string& error) {
    auto b = std::make_unique<CyphysBackend>();
    if (!b->configure(options, error)) return nullptr;
    return b;
}

} // namespace cmp
