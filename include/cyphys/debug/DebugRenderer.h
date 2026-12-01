#pragma once

#include <cyskalyr/geom/Aabb.h>
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <cstdint>

namespace cyphys {

/// Graphics-API-agnostic debug draw interface (feeds Cyveyl / Cy3DView / CyGameSDK).
class IDebugRenderer {
public:
    virtual ~IDebugRenderer() = default;

    virtual void drawLine(const cyskalyr::DVec3& a, const cyskalyr::DVec3& b, uint32_t rgba) = 0;
    virtual void drawTriangle(const cyskalyr::DVec3& a, const cyskalyr::DVec3& b, const cyskalyr::DVec3& c, uint32_t rgba) {
        drawLine(a, b, rgba);
        drawLine(b, c, rgba);
        drawLine(c, a, rgba);
    }
    virtual void drawAabb(const cyskalyr::DAabb& box, uint32_t rgba) {
        const cyskalyr::DVec3 c000{box.lower.x, box.lower.y, box.lower.z};
        const cyskalyr::DVec3 c100{box.upper.x, box.lower.y, box.lower.z};
        const cyskalyr::DVec3 c010{box.lower.x, box.upper.y, box.lower.z};
        const cyskalyr::DVec3 c110{box.upper.x, box.upper.y, box.lower.z};
        const cyskalyr::DVec3 c001{box.lower.x, box.lower.y, box.upper.z};
        const cyskalyr::DVec3 c101{box.upper.x, box.lower.y, box.upper.z};
        const cyskalyr::DVec3 c011{box.lower.x, box.upper.y, box.upper.z};
        const cyskalyr::DVec3 c111{box.upper.x, box.upper.y, box.upper.z};
        drawLine(c000, c100, rgba); drawLine(c100, c110, rgba);
        drawLine(c110, c010, rgba); drawLine(c010, c000, rgba);
        drawLine(c001, c101, rgba); drawLine(c101, c111, rgba);
        drawLine(c111, c011, rgba); drawLine(c011, c001, rgba);
        drawLine(c000, c001, rgba); drawLine(c100, c101, rgba);
        drawLine(c110, c111, rgba); drawLine(c010, c011, rgba);
    }
};

} // namespace cyphys
