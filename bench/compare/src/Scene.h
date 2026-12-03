// Engine-neutral scene description shared by every backend of the comparison.
//
// Units and frame are Cyngine's: 1 unit = 1 cm, +X forward, +Y right, +Z up, kg, s. Quaternions are
// (x, y, z, w) with the usual formula q = (axis * sin(a/2), cos(a/2)); a backend converts to its
// own units (Jolt: metres) and keeps the axes as they are (gravity says where "down" is).
//
// The structures are plain data with no dependency, so another harness (an Unreal program for
// Chaos, Box3D in C) can rebuild exactly the same scene from the JSON that SceneJson writes.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace cmp {

struct Vec3d {
    double x = 0.0, y = 0.0, z = 0.0;
};

struct Vec3f {
    float x = 0.0f, y = 0.0f, z = 0.0f;
};

struct Quatf {
    float x = 0.0f, y = 0.0f, z = 0.0f, w = 1.0f;
};

enum class ShapeKind : uint8_t {
    Box,         // halfExtents
    Sphere,      // radius
    Capsule,     // radius, halfHeight: segment along local Z from -halfHeight to +halfHeight
    ConvexHull,  // points (local, cm)
    TriangleMesh // vertices + indices (static only); cross(v1 - v0, v2 - v0) is the front normal
};

struct ShapeDesc {
    ShapeKind kind = ShapeKind::Box;
    Vec3f halfExtents{50.0f, 50.0f, 50.0f};
    float radius = 50.0f;
    float halfHeight = 50.0f;
    std::vector<Vec3f> points;   // ConvexHull
    std::vector<Vec3f> vertices; // TriangleMesh
    std::vector<uint32_t> indices;
};

enum class Motion : uint8_t { Static, Kinematic, Dynamic };

struct BodyDesc {
    uint32_t shape = 0; // index into Scene::shapes
    Motion motion = Motion::Dynamic;
    Vec3d position;
    Quatf rotation;
    Vec3f linearVelocity;
    Vec3f angularVelocity;
    float density = 1.0e-3f; // kg/cm^3 (water)
    float friction = 0.6f;
    float restitution = 0.0f;
    float linearDamping = 0.05f;
    float angularDamping = 0.05f;
    bool ccd = false;
    /// Stacking and joint scenes keep their bodies awake so the solver is measured, not sleeping.
    bool allowSleep = true;
    /// Bodies that share a nonzero group belong to one articulated object (a ragdoll): the bodies
    /// of a joint with collideConnected == false must not collide.
    uint32_t group = 0;
};

enum class JointKind : uint8_t {
    Point,    // ball and socket at anchor
    Hinge,    // rotation about axis, limits [lower, upper] rad when limited
    Fixed,    // weld at the bodies' current relative pose
    ConeTwist // twist about axis in [twistLower, twistUpper], swing cone of half angle swing
};

/// Joint frames are given in world space at the scene's initial poses: anchor, axis (twist / hinge
/// axis) and normal (a unit vector perpendicular to axis).
struct JointDesc {
    JointKind kind = JointKind::Point;
    uint32_t bodyA = 0;
    uint32_t bodyB = 0;
    Vec3d anchor;
    Vec3f axis{1.0f, 0.0f, 0.0f};
    Vec3f normal{0.0f, 1.0f, 0.0f};
    bool limited = false;
    float lower = 0.0f;
    float upper = 0.0f;
    float swing = 0.0f;
    float twistLower = 0.0f;
    float twistUpper = 0.0f;
    bool collideConnected = false;
};

struct RayDesc {
    Vec3d origin;
    Vec3f direction; // unit
    float maxDistance = 0.0f;
};

/// What the quality metrics look at (set by the scene generator).
struct Checks {
    /// Bodies rest on the plane z = groundZ: measure how far the lowest point of each body sinks below it.
    bool flatGround = false;
    double groundZ = 0.0;
    /// Height field z = f(x, y) of the terrain mesh (piecewise linear over a grid of cells).
    bool terrain = false;
    double terrainOriginX = 0.0, terrainOriginY = 0.0, terrainCell = 0.0;
    int terrainCells = 0;
    std::vector<float> terrainHeights; // (cells + 1)^2, x major
    /// The scene should come to rest: report speeds and sleeping bodies at the end.
    bool settles = false;
    /// Index of a body whose displacement from its initial position is reported (top of a tower).
    int trackedBody = -1;
    /// Bodies at most this far from their start are "in place" (pyramids): count the others.
    double displacedThreshold = 0.0;
    /// CCD: bodies moving along +X must stop before x = wallX.
    bool ccdWall = false;
    double wallX = 0.0;
};

struct Scene {
    std::string name;
    std::string description;
    float dt = 1.0f / 60.0f;
    int frames = 600;
    Vec3f gravity{0.0f, 0.0f, -981.0f};
    std::vector<ShapeDesc> shapes;
    std::vector<BodyDesc> bodies;
    std::vector<JointDesc> joints;
    /// Query scenes step once (so every engine builds its acceleration structures), then cast these rays.
    std::vector<RayDesc> rays;
    int rayRepeats = 1;
    Checks checks;
};

} // namespace cmp
