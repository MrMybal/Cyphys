#include "cyphys/math/DeterminismMath.h"

#include <cmath>

namespace cyphys::math {

float deterministicSum(const float* values, size_t count) noexcept {
    if (!values || count == 0) {
        return 0.0f;
    }
    // Fixed 8-lane reduction tree matching SIMD horizontal reduction order.
    float lanes[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        lanes[0] += values[i + 0];
        lanes[1] += values[i + 1];
        lanes[2] += values[i + 2];
        lanes[3] += values[i + 3];
        lanes[4] += values[i + 4];
        lanes[5] += values[i + 5];
        lanes[6] += values[i + 6];
        lanes[7] += values[i + 7];
    }
    float total = ((lanes[0] + lanes[1]) + (lanes[2] + lanes[3]))
                + ((lanes[4] + lanes[5]) + (lanes[6] + lanes[7]));
    for (; i < count; ++i) {
        total += values[i];
    }
    return canonicalZero(total);
}

float detSin(float x) noexcept {
    return canonicalZero(std::sin(x));
}

float detCos(float x) noexcept {
    return canonicalZero(std::cos(x));
}

float detAtan2(float y, float x) noexcept {
    return canonicalZero(std::atan2(y, x));
}

} // namespace cyphys::math
