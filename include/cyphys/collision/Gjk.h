#pragma once

#include "cyphys/collision/Shape.h"
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <cstdint>

namespace cyphys {

/// Convex support source for GJK / EPA, expressed in a common frame (island/pair-local space).
///
/// Three flavours:
///  - Shape:    a convex Shape placed by `transform` (full support, radius 0);
///  - Points:   an explicit point set (triangle, segment...) already in the common frame (not owned);
///  - Core:     a point (sphere) or segment (capsule) core stored by value, inflated by `radius`.
/// GJK on cores converges in a few iterations instead of the slow linear convergence of curved supports;
/// distances are then reduced by the radii. The struct is freely copyable (cores are stored by value).
struct GjkConvex {
    enum class Kind : uint8_t { Shape = 0, Points = 1, Core = 2 };

    Kind kind = Kind::Shape;
    const Shape* shape = nullptr;
    cyskalyr::RigidTransform transform = cyskalyr::RigidTransform::identity();
    const cyskalyr::Vec3* points = nullptr;
    uint32_t pointCount = 0;
    cyskalyr::Vec3 core[2] = {};
    uint32_t coreCount = 0;
    float radius = 0.0f;

    /// Core proxy when possible (sphere -> point + r, capsule -> segment + r), full shape support otherwise.
    [[nodiscard]] static GjkConvex fromShapeCore(const Shape& s, const cyskalyr::RigidTransform& tf) noexcept;
    /// Full-support proxy (radius folded into the support function), used by EPA.
    [[nodiscard]] static GjkConvex fromShapeFull(const Shape& s, const cyskalyr::RigidTransform& tf) noexcept;
    /// Explicit point set (e.g. a triangle) in the common frame. `pts` must outlive the proxy.
    [[nodiscard]] static GjkConvex fromPoints(const cyskalyr::Vec3* pts, uint32_t count) noexcept;

    /// Support point of the core along dir (common frame). Ties resolve to the lowest vertex index.
    [[nodiscard]] cyskalyr::Vec3 support(const cyskalyr::Vec3& dir) const noexcept;
    /// A point inside the core (used to seed the search direction).
    [[nodiscard]] cyskalyr::Vec3 center() const noexcept;
};

struct GjkSimplexVertex {
    cyskalyr::Vec3 p = cyskalyr::Vec3::zero(); // pA - pB
    cyskalyr::Vec3 pA = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 pB = cyskalyr::Vec3::zero();
};

struct GjkResult {
    /// Cores overlap (or touch within tolerance): `simplex` seeds EPA.
    bool intersecting = false;
    /// Early-out: the core-distance lower bound already exceeded maxDistance (normal/points approximate).
    bool beyondMaxDistance = false;
    /// Distance between the cores (radii NOT subtracted).
    float coreDistance = 0.0f;
    /// Unit normal pointing from A toward B (valid when !intersecting).
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    /// Closest points (witnesses) on the cores of A and B.
    cyskalyr::Vec3 coreA = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 coreB = cyskalyr::Vec3::zero();
    uint32_t iterations = 0;
    GjkSimplexVertex simplex[4] = {};
    int simplexCount = 0;
};

/// GJK distance with a Johnson-style (Voronoi region / barycentric) closest-point sub-algorithm.
/// Terminates on ||v||^2 - v.w <= eps ||v||^2, on lack of progress, on a repeated support point, or after a
/// bounded number of iterations, always returning the best valid upper bound and its witness points.
/// `maxDistance` >= 0 enables an early-out once the core-distance lower bound exceeds it.
[[nodiscard]] GjkResult gjkDistance(const GjkConvex& a, const GjkConvex& b, float maxDistance = -1.0f) noexcept;

struct EpaResult {
    /// Unit normal pointing from A toward B (direction B must move to separate).
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    /// Penetration depth (>= 0).
    float depth = 0.0f;
    cyskalyr::Vec3 pointA = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 pointB = cyskalyr::Vec3::zero();
};

/// Expanding Polytope Algorithm on the FULL supports of a and b (fromShapeFull / fromPoints proxies), seeded
/// by an intersecting GJK simplex (rebuilt into a non-degenerate tetrahedron when needed). Faces are
/// oriented with the polytope centroid (robust when the origin lies on the boundary). Fixed-size storage,
/// no heap allocation; terminates gracefully with the best face found when storage is exhausted.
[[nodiscard]] bool epaPenetration(
    const GjkConvex& a,
    const GjkConvex& b,
    const GjkResult& gjk,
    EpaResult& out) noexcept;

struct ConvexDistanceResult {
    /// Signed surface distance: > 0 gap, < 0 penetration depth.
    float separation = 0.0f;
    /// Unit normal pointing from A toward B.
    cyskalyr::Vec3 normal = cyskalyr::Vec3::unitZ();
    /// Surface points of A and B.
    cyskalyr::Vec3 pointA = cyskalyr::Vec3::zero();
    cyskalyr::Vec3 pointB = cyskalyr::Vec3::zero();
};

/// Signed distance between two convex proxies built with fromShapeCore / fromPoints. Uses GJK on cores and
/// falls back to EPA on full supports when the cores intersect. Returns false when separated by more than
/// maxDistance (maxDistance >= 0) or on fully degenerate input. When the cores do not intersect,
/// `separatingDirection` (optional) receives the unit direction from a to b that GJK ended on: the supports of
/// the two cores along it are at least as far apart as the distance GJK measured or bounded.
[[nodiscard]] bool convexSignedDistance(
    const GjkConvex& a,
    const GjkConvex& b,
    float maxDistance,
    ConvexDistanceResult& out,
    cyskalyr::Vec3* separatingDirection = nullptr) noexcept;

} // namespace cyphys
