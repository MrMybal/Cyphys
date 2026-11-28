#pragma once

#include "cyphys/math/Bounds.h"
#include "cyphys/math/Lwc.h"

#include <cstdint>

namespace cyphys {

/// Graphics-API-agnostic debug draw interface (feeds Cyveyl / Cy3DView / CyGameSDK).
class IDebugRenderer {
public:
    virtual ~IDebugRenderer() = default;

    virtual void drawLine(const WorldPos& a, const WorldPos& b, uint32_t rgba) = 0;
    virtual void drawTriangle(const WorldPos& a, const WorldPos& b, const WorldPos& c, uint32_t rgba) {
        drawLine(a, b, rgba);
        drawLine(b, c, rgba);
        drawLine(c, a, rgba);
    }
    virtual void drawAabb(const Aabb3d& box, uint32_t rgba) {
        const WorldPos c000{box.min.x, box.min.y, box.min.z};
        const WorldPos c100{box.max.x, box.min.y, box.min.z};
        const WorldPos c010{box.min.x, box.max.y, box.min.z};
        const WorldPos c110{box.max.x, box.max.y, box.min.z};
        const WorldPos c001{box.min.x, box.min.y, box.max.z};
        const WorldPos c101{box.max.x, box.min.y, box.max.z};
        const WorldPos c011{box.min.x, box.max.y, box.max.z};
        const WorldPos c111{box.max.x, box.max.y, box.max.z};
        drawLine(c000, c100, rgba); drawLine(c100, c110, rgba);
        drawLine(c110, c010, rgba); drawLine(c010, c000, rgba);
        drawLine(c001, c101, rgba); drawLine(c101, c111, rgba);
        drawLine(c111, c011, rgba); drawLine(c011, c001, rgba);
        drawLine(c000, c001, rgba); drawLine(c100, c101, rgba);
        drawLine(c110, c111, rgba); drawLine(c010, c011, rgba);
    }
};

} // namespace cyphys
