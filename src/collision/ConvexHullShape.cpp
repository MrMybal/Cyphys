#include "cyphys/collision/ConvexHullShape.h"

#include <limits>
#include <utility>

namespace cyphys {

ConvexHullShape::ConvexHullShape(
    std::vector<Vec3> vertices,
    std::vector<ConvexFace> faces,
    std::vector<uint32_t> faceIndices,
    float volume,
    Vec3 centerOfMass,
    InertiaTensor unitInertia) noexcept
    : vertices_(std::move(vertices)),
      faces_(std::move(faces)),
      faceIndices_(std::move(faceIndices)),
      volume_(math::max(volume, math::kEpsilon)),
      centerOfMass_(centerOfMass),
      unitInertia_(unitInertia) {
    flags_ = ShapeFlag_SimpleCollision;
    bounds_ = Aabb3f::empty();
    for (const Vec3& v : vertices_) {
        bounds_.expand(v);
    }
    if (!bounds_.isValid()) {
        bounds_ = Aabb3f::fromCenterExtents(Vec3::zero(), {0.01f, 0.01f, 0.01f});
    }
}

Vec3 ConvexHullShape::support(const Vec3& dir) const noexcept {
    if (vertices_.empty()) {
        return Vec3::zero();
    }
    float bestDot = -std::numeric_limits<float>::max();
    size_t bestIdx = 0;
    for (size_t i = 0; i < vertices_.size(); ++i) {
        const float d = vertices_[i].dot(dir);
        if (d > bestDot) {
            bestDot = d;
            bestIdx = i;
        }
    }
    return vertices_[bestIdx];
}

MassProperties ConvexHullShape::computeMassProperties(float density) const noexcept {
    const float mass = math::max(volume_ * density, math::kEpsilon);
    const Mat3 scaledInertia = unitInertia_.matrix * density;
    return MassProperties{mass, volume_, centerOfMass_, InertiaTensor{scaledInertia}};
}

bool ConvexHullShape::raycastLocal(
    const Vec3& origin,
    const Vec3& dir,
    float maxT,
    LocalRayHit& outHit,
    CpuBackend,
    const LocalAlphaTestFn&) const {
    if (faces_.empty()) {
        return false;
    }

    // Cyrus-Beck convex polyhedron clipping.
    float tEnter = 0.0f;
    float tExit = maxT;
    int enterFace = -1;

    for (size_t i = 0; i < faces_.size(); ++i) {
        const ConvexFace& f = faces_[i];
        const float num = f.distance - f.normal.dot(origin);
        const float den = f.normal.dot(dir);

        if (math::abs(den) <= math::kSmallEpsilon) {
            // Ray parallel to plane: outside if origin is on positive side (num < 0)
            if (num < 0.0f) {
                return false;
            }
        } else {
            const float t = num / den;
            if (den < 0.0f) {
                // Entering half-space
                if (t > tEnter) {
                    tEnter = t;
                    enterFace = static_cast<int>(i);
                }
            } else {
                // Exiting half-space
                if (t < tExit) {
                    tExit = t;
                }
            }
            if (tEnter > tExit) {
                return false;
            }
        }
    }

    if (tEnter < 0.0f || tEnter > maxT) {
        return false;
    }

    outHit.t = tEnter;
    outHit.normal = (enterFace >= 0) ? faces_[static_cast<size_t>(enterFace)].normal : (-dir).normalized(Vec3::unitY());
    outHit.subIndex = (enterFace >= 0) ? static_cast<uint32_t>(enterFace) : 0u;
    outHit.materialSlotId = 0;
    return true;
}

} // namespace cyphys
