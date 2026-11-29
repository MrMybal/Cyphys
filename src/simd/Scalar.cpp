#include "simd/SimdKernels.h"

namespace cyphys::simd::detail {

namespace {

inline float fminExact(float a, float b) noexcept {
    return (a < b) ? a : b;
}

inline float fmaxExact(float a, float b) noexcept {
    return (a > b) ? a : b;
}

} // namespace

void mulAddFloatScalar(float* out, const float* a, const float* b, float scale, size_t count) noexcept {
    for (size_t i = 0; i < count; ++i) {
        const float prod = b[i] * scale;
        out[i] = a[i] + prod;
    }
}

float dotFloatScalar(const float* a, const float* b, size_t count) noexcept {
    float acc[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        for (size_t lane = 0; lane < 8; ++lane) {
            const float prod = a[i + lane] * b[i + lane];
            acc[lane] = acc[lane] + prod;
        }
    }
    float total = ((acc[0] + acc[1]) + (acc[2] + acc[3]))
                + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
    for (; i < count; ++i) {
        const float prod = a[i] * b[i];
        total = total + prod;
    }
    return (total == 0.0f) ? 0.0f : total;
}

uint32_t intersectRayAabb4Scalar(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[4],
    const float minY[4],
    const float minZ[4],
    const float maxX[4],
    const float maxY[4],
    const float maxZ[4],
    float outTMin[4]) noexcept {
    uint32_t mask = 0;
    for (int i = 0; i < 4; ++i) {
        const float tx1 = (minX[i] - rayOrigin[0]) * rayInvDir[0];
        const float tx2 = (maxX[i] - rayOrigin[0]) * rayInvDir[0];
        float tmin = fminExact(tx1, tx2);
        float tmax = fmaxExact(tx1, tx2);

        const float ty1 = (minY[i] - rayOrigin[1]) * rayInvDir[1];
        const float ty2 = (maxY[i] - rayOrigin[1]) * rayInvDir[1];
        tmin = fmaxExact(tmin, fminExact(ty1, ty2));
        tmax = fminExact(tmax, fmaxExact(ty1, ty2));

        const float tz1 = (minZ[i] - rayOrigin[2]) * rayInvDir[2];
        const float tz2 = (maxZ[i] - rayOrigin[2]) * rayInvDir[2];
        tmin = fmaxExact(tmin, fminExact(tz1, tz2));
        tmax = fminExact(tmax, fmaxExact(tz1, tz2));

        const float clampedMin = fmaxExact(0.0f, tmin);
        outTMin[i] = clampedMin;
        if (tmax >= clampedMin && clampedMin <= rayMaxT) {
            mask |= (1u << static_cast<uint32_t>(i));
        }
    }
    return mask;
}

uint32_t intersectRayAabb8Scalar(
    const float rayOrigin[3],
    const float rayInvDir[3],
    float rayMaxT,
    const float minX[8],
    const float minY[8],
    const float minZ[8],
    const float maxX[8],
    const float maxY[8],
    const float maxZ[8],
    float outTMin[8]) noexcept {
    const uint32_t lo = intersectRayAabb4Scalar(
        rayOrigin, rayInvDir, rayMaxT,
        minX, minY, minZ, maxX, maxY, maxZ, outTMin);
    const uint32_t hi = intersectRayAabb4Scalar(
        rayOrigin, rayInvDir, rayMaxT,
        minX + 4, minY + 4, minZ + 4, maxX + 4, maxY + 4, maxZ + 4, outTMin + 4);
    return lo | (hi << 4);
}

} // namespace cyphys::simd::detail

namespace cyphys::simd::detail {

uint32_t overlapAabb8Scalar(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                            const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept {
    uint32_t mask = 0;
    for (uint32_t i = 0; i < 8; ++i) {
        const bool o = minX[i] <= qMax[0] && maxX[i] >= qMin[0]
                    && minY[i] <= qMax[1] && maxY[i] >= qMin[1]
                    && minZ[i] <= qMax[2] && maxZ[i] >= qMin[2];
        if (o) mask |= (1u << i);
    }
    return mask;
}

} // namespace cyphys::simd::detail