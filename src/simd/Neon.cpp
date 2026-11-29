#include "simd/SimdKernels.h"

#include <arm_neon.h>

namespace cyphys::simd::detail {

void mulAddFloatNeon(float* out, const float* a, const float* b, float scale, size_t count) noexcept {
    const float32x4_t vScale = vdupq_n_f32(scale);
    size_t i = 0;
    for (; i + 4 <= count; i += 4) {
        const float32x4_t va = vld1q_f32(a + i);
        const float32x4_t vb = vld1q_f32(b + i);
        const float32x4_t vp = vmulq_f32(vb, vScale);
        const float32x4_t vr = vaddq_f32(va, vp);
        vst1q_f32(out + i, vr);
    }
    for (; i < count; ++i) {
        const float prod = b[i] * scale;
        out[i] = a[i] + prod;
    }
}

float dotFloatNeon(const float* a, const float* b, size_t count) noexcept {
    float32x4_t acc0 = vdupq_n_f32(0.0f);
    float32x4_t acc1 = vdupq_n_f32(0.0f);
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        acc0 = vaddq_f32(acc0, vmulq_f32(vld1q_f32(a + i), vld1q_f32(b + i)));
        acc1 = vaddq_f32(acc1, vmulq_f32(vld1q_f32(a + i + 4), vld1q_f32(b + i + 4)));
    }
    alignas(16) float lo[4];
    alignas(16) float hi[4];
    vst1q_f32(lo, acc0);
    vst1q_f32(hi, acc1);
    float total = ((lo[0] + lo[1]) + (lo[2] + lo[3]))
                + ((hi[0] + hi[1]) + (hi[2] + hi[3]));
    for (; i < count; ++i) {
        const float prod = a[i] * b[i];
        total = total + prod;
    }
    return (total == 0.0f) ? 0.0f : total;
}

uint32_t intersectRayAabb4Neon(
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
    const float32x4_t ox = vdupq_n_f32(rayOrigin[0]);
    const float32x4_t oy = vdupq_n_f32(rayOrigin[1]);
    const float32x4_t oz = vdupq_n_f32(rayOrigin[2]);
    const float32x4_t ix = vdupq_n_f32(rayInvDir[0]);
    const float32x4_t iy = vdupq_n_f32(rayInvDir[1]);
    const float32x4_t iz = vdupq_n_f32(rayInvDir[2]);

    const float32x4_t tx1 = vmulq_f32(vsubq_f32(vld1q_f32(minX), ox), ix);
    const float32x4_t tx2 = vmulq_f32(vsubq_f32(vld1q_f32(maxX), ox), ix);
    float32x4_t tmin = vminq_f32(tx1, tx2);
    float32x4_t tmax = vmaxq_f32(tx1, tx2);

    const float32x4_t ty1 = vmulq_f32(vsubq_f32(vld1q_f32(minY), oy), iy);
    const float32x4_t ty2 = vmulq_f32(vsubq_f32(vld1q_f32(maxY), oy), iy);
    tmin = vmaxq_f32(tmin, vminq_f32(ty1, ty2));
    tmax = vminq_f32(tmax, vmaxq_f32(ty1, ty2));

    const float32x4_t tz1 = vmulq_f32(vsubq_f32(vld1q_f32(minZ), oz), iz);
    const float32x4_t tz2 = vmulq_f32(vsubq_f32(vld1q_f32(maxZ), oz), iz);
    tmin = vmaxq_f32(tmin, vminq_f32(tz1, tz2));
    tmax = vminq_f32(tmax, vmaxq_f32(tz1, tz2));

    const float32x4_t clampedMin = vmaxq_f32(vdupq_n_f32(0.0f), tmin);
    vst1q_f32(outTMin, clampedMin);

    const uint32x4_t c1 = vcgeq_f32(tmax, clampedMin);
    const uint32x4_t c2 = vcleq_f32(clampedMin, vdupq_n_f32(rayMaxT));
    const uint32x4_t hit = vandq_u32(c1, c2);
    alignas(16) uint32_t lanes[4];
    vst1q_u32(lanes, hit);
    uint32_t mask = 0;
    for (uint32_t i = 0; i < 4; ++i) {
        if (lanes[i] != 0) {
            mask |= (1u << i);
        }
    }
    return mask;
}

uint32_t intersectRayAabb8Neon(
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
    const uint32_t lo = intersectRayAabb4Neon(
        rayOrigin, rayInvDir, rayMaxT,
        minX, minY, minZ, maxX, maxY, maxZ, outTMin);
    const uint32_t hi = intersectRayAabb4Neon(
        rayOrigin, rayInvDir, rayMaxT,
        minX + 4, minY + 4, minZ + 4, maxX + 4, maxY + 4, maxZ + 4, outTMin + 4);
    return lo | (hi << 4);
}

} // namespace cyphys::simd::detail

namespace cyphys::simd::detail {

namespace {

inline uint32_t overlap4Neon(const float qMin[3], const float qMax[3], const float* minX, const float* minY,
                             const float* minZ, const float* maxX, const float* maxY, const float* maxZ) noexcept {
    uint32x4_t m = vandq_u32(vcleq_f32(vld1q_f32(minX), vdupq_n_f32(qMax[0])),
                             vcgeq_f32(vld1q_f32(maxX), vdupq_n_f32(qMin[0])));
    m = vandq_u32(m, vcleq_f32(vld1q_f32(minY), vdupq_n_f32(qMax[1])));
    m = vandq_u32(m, vcgeq_f32(vld1q_f32(maxY), vdupq_n_f32(qMin[1])));
    m = vandq_u32(m, vcleq_f32(vld1q_f32(minZ), vdupq_n_f32(qMax[2])));
    m = vandq_u32(m, vcgeq_f32(vld1q_f32(maxZ), vdupq_n_f32(qMin[2])));
    alignas(16) uint32_t lanes[4];
    vst1q_u32(lanes, m);
    return (lanes[0] & 1u) | ((lanes[1] & 1u) << 1) | ((lanes[2] & 1u) << 2) | ((lanes[3] & 1u) << 3);
}

} // namespace

uint32_t overlapAabb8Neon(const float qMin[3], const float qMax[3], const float minX[8], const float minY[8],
                          const float minZ[8], const float maxX[8], const float maxY[8], const float maxZ[8]) noexcept {
    const uint32_t lo = overlap4Neon(qMin, qMax, minX, minY, minZ, maxX, maxY, maxZ);
    const uint32_t hi = overlap4Neon(qMin, qMax, minX + 4, minY + 4, minZ + 4, maxX + 4, maxY + 4, maxZ + 4);
    return lo | (hi << 4);
}

} // namespace cyphys::simd::detail