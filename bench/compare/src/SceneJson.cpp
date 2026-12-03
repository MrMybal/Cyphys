#include "SceneJson.h"

#include <cstdio>
#include <string>

namespace cmp {
namespace {

/// Shortest text that reads back to the same float / double ("%.9g" / "%.17g").
std::string num(float v) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.9g", static_cast<double>(v));
    return buf;
}
std::string num(double v) {
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%.17g", v);
    return buf;
}
std::string vec(const Vec3f& v) { return "[" + num(v.x) + "," + num(v.y) + "," + num(v.z) + "]"; }
std::string vec(const Vec3d& v) { return "[" + num(v.x) + "," + num(v.y) + "," + num(v.z) + "]"; }
std::string quat(const Quatf& q) { return "[" + num(q.x) + "," + num(q.y) + "," + num(q.z) + "," + num(q.w) + "]"; }
std::string str(const std::string& s) {
    std::string r = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') r += '\\';
        r += c;
    }
    return r + "\"";
}

const char* shapeKind(ShapeKind k) {
    switch (k) {
    case ShapeKind::Box: return "box";
    case ShapeKind::Sphere: return "sphere";
    case ShapeKind::Capsule: return "capsule";
    case ShapeKind::ConvexHull: return "convex_hull";
    case ShapeKind::TriangleMesh: return "triangle_mesh";
    }
    return "?";
}
const char* motion(Motion m) {
    switch (m) {
    case Motion::Static: return "static";
    case Motion::Kinematic: return "kinematic";
    case Motion::Dynamic: return "dynamic";
    }
    return "?";
}
const char* jointKind(JointKind k) {
    switch (k) {
    case JointKind::Point: return "point";
    case JointKind::Hinge: return "hinge";
    case JointKind::Fixed: return "fixed";
    case JointKind::ConeTwist: return "cone_twist";
    }
    return "?";
}

} // namespace

void writeSceneJson(std::ostream& out, const Scene& s) {
    out << "{\n  \"format\": \"cyphys-compare-scene\",\n  \"version\": 1,\n"
        << "  \"units\": {\"length\": \"cm\", \"mass\": \"kg\", \"time\": \"s\", \"up\": \"+Z\", \"forward\": \"+X\", "
           "\"right\": \"+Y\", \"quaternion\": \"xyzw\"},\n"
        << "  \"name\": " << str(s.name) << ",\n  \"description\": " << str(s.description) << ",\n"
        << "  \"dt\": " << num(s.dt) << ",\n  \"frames\": " << s.frames << ",\n  \"gravity\": " << vec(s.gravity)
        << ",\n  \"rayRepeats\": " << s.rayRepeats << ",\n";

    out << "  \"shapes\": [";
    for (size_t i = 0; i < s.shapes.size(); ++i) {
        const auto& sh = s.shapes[i];
        out << (i ? ",\n    " : "\n    ") << "{\"kind\": \"" << shapeKind(sh.kind) << "\"";
        switch (sh.kind) {
        case ShapeKind::Box: out << ", \"halfExtents\": " << vec(sh.halfExtents); break;
        case ShapeKind::Sphere: out << ", \"radius\": " << num(sh.radius); break;
        case ShapeKind::Capsule:
            out << ", \"radius\": " << num(sh.radius) << ", \"halfHeight\": " << num(sh.halfHeight) << ", \"axis\": \"Z\"";
            break;
        case ShapeKind::ConvexHull:
            out << ", \"points\": [";
            for (size_t k = 0; k < sh.points.size(); ++k) out << (k ? "," : "") << vec(sh.points[k]);
            out << "]";
            break;
        case ShapeKind::TriangleMesh:
            out << ", \"vertices\": [";
            for (size_t k = 0; k < sh.vertices.size(); ++k) out << (k ? "," : "") << vec(sh.vertices[k]);
            out << "], \"indices\": [";
            for (size_t k = 0; k < sh.indices.size(); ++k) out << (k ? "," : "") << sh.indices[k];
            out << "]";
            break;
        }
        out << "}";
    }
    out << "\n  ],\n  \"bodies\": [";
    for (size_t i = 0; i < s.bodies.size(); ++i) {
        const auto& b = s.bodies[i];
        out << (i ? ",\n    " : "\n    ") << "{\"shape\": " << b.shape << ", \"motion\": \"" << motion(b.motion)
            << "\", \"position\": " << vec(b.position) << ", \"rotation\": " << quat(b.rotation)
            << ", \"linearVelocity\": " << vec(b.linearVelocity) << ", \"angularVelocity\": " << vec(b.angularVelocity)
            << ", \"density\": " << num(b.density) << ", \"friction\": " << num(b.friction)
            << ", \"restitution\": " << num(b.restitution) << ", \"linearDamping\": " << num(b.linearDamping)
            << ", \"angularDamping\": " << num(b.angularDamping) << ", \"ccd\": " << (b.ccd ? "true" : "false") << ", \"allowSleep\": " << (b.allowSleep ? "true" : "false")
            << ", \"group\": " << b.group << "}";
    }
    out << "\n  ],\n  \"joints\": [";
    for (size_t i = 0; i < s.joints.size(); ++i) {
        const auto& j = s.joints[i];
        out << (i ? ",\n    " : "\n    ") << "{\"kind\": \"" << jointKind(j.kind) << "\", \"bodyA\": " << j.bodyA
            << ", \"bodyB\": " << j.bodyB << ", \"anchor\": " << vec(j.anchor) << ", \"axis\": " << vec(j.axis)
            << ", \"normal\": " << vec(j.normal) << ", \"limited\": " << (j.limited ? "true" : "false")
            << ", \"lower\": " << num(j.lower) << ", \"upper\": " << num(j.upper) << ", \"swing\": " << num(j.swing)
            << ", \"twistLower\": " << num(j.twistLower) << ", \"twistUpper\": " << num(j.twistUpper)
            << ", \"collideConnected\": " << (j.collideConnected ? "true" : "false") << "}";
    }
    out << "\n  ],\n  \"rays\": [";
    for (size_t i = 0; i < s.rays.size(); ++i) {
        const auto& r = s.rays[i];
        out << (i ? ",\n    " : "\n    ") << "{\"origin\": " << vec(r.origin) << ", \"direction\": " << vec(r.direction)
            << ", \"maxDistance\": " << num(r.maxDistance) << "}";
    }
    const auto& c = s.checks;
    out << "\n  ],\n  \"checks\": {\"flatGround\": " << (c.flatGround ? "true" : "false") << ", \"groundZ\": " << num(c.groundZ)
        << ", \"terrain\": " << (c.terrain ? "true" : "false") << ", \"settles\": " << (c.settles ? "true" : "false")
        << ", \"trackedBody\": " << c.trackedBody << ", \"displacedThreshold\": " << num(c.displacedThreshold)
        << ", \"ccdWall\": " << (c.ccdWall ? "true" : "false") << ", \"wallX\": " << num(c.wallX) << "}\n}\n";
}

} // namespace cmp
