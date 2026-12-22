#pragma once

#include <cyskalyr/core/Constants.h>
#include <cyskalyr/core/Scalar.h>
#include <cyskalyr/linear/Mat3.h>
#include <cyskalyr/linear/Vec3.h>

#include "cyphys/core/FpStrictBegin.h"

namespace cyphys {

/// A symmetric 3x3 matrix on six numbers: the diagonal, then the three terms above it. What the solver keeps of
/// the world inverse inertia of a body.
struct SymMat3 {
    float xx = 0.0f;
    float yy = 0.0f;
    float zz = 0.0f;
    float xy = 0.0f;
    float xz = 0.0f;
    float yz = 0.0f;

    [[nodiscard]] static SymMat3 zero() noexcept {
        return SymMat3{};
    }

    /// The diagonal and the upper triangle of m. A world inverse inertia R I R^T computed in f32 is symmetric to
    /// rounding only: the terms under the diagonal are dropped.
    [[nodiscard]] static SymMat3 fromUpper(const cyskalyr::Mat3& m) noexcept {
        return SymMat3{m.c0.x, m.c1.y, m.c2.z, m.c1.x, m.c2.x, m.c2.y};
    }

    [[nodiscard]] cyskalyr::Mat3 toMat3() const noexcept {
        return cyskalyr::Mat3{
            cyskalyr::Vec3{xx, xy, xz},
            cyskalyr::Vec3{xy, yy, yz},
            cyskalyr::Vec3{xz, yz, zz},
        };
    }
};

/// m v, with the operations of cyskalyr::Mat3 times a vector on the full matrix: (c0 v.x + c1 v.y) + c2 v.z.
[[nodiscard]] inline cyskalyr::Vec3 operator*(const SymMat3& m, const cyskalyr::Vec3& v) noexcept {
    return cyskalyr::Vec3{
        (m.xx * v.x + m.xy * v.y) + m.xz * v.z,
        (m.xy * v.x + m.yy * v.y) + m.yz * v.z,
        (m.xz * v.x + m.yz * v.y) + m.zz * v.z,
    };
}

/// Symmetric 3x3 inertia tensor, kg.cm^2, about the centre of mass in body axes, with factories for the
/// primitive shapes.
struct InertiaTensor {
    cyskalyr::Mat3 matrix{};

    [[nodiscard]] static InertiaTensor zero() noexcept {
        return InertiaTensor{cyskalyr::Mat3::zero()};
    }

    [[nodiscard]] static InertiaTensor fromDiagonal(const cyskalyr::Vec3& diagonal) noexcept {
        return InertiaTensor{cyskalyr::Mat3::fromScale(diagonal)};
    }

    [[nodiscard]] static InertiaTensor sphere(float mass, float radius) noexcept {
        const float i = 0.4f * mass * radius * radius;
        return fromDiagonal({i, i, i});
    }

    [[nodiscard]] static InertiaTensor box(float mass, const cyskalyr::Vec3& halfExtents) noexcept {
        const float sx = 2.0f * halfExtents.x;
        const float sy = 2.0f * halfExtents.y;
        const float sz = 2.0f * halfExtents.z;
        const float c = mass / 12.0f;
        return fromDiagonal({
            c * (sy * sy + sz * sz),
            c * (sx * sx + sz * sz),
            c * (sx * sx + sy * sy),
        });
    }

    /// Capsule along the Z axis (up): cylinder of height 2*halfHeight + 2 hemispheres of radius r (cm, kg.cm^2).
    [[nodiscard]] static InertiaTensor capsuleZ(float mass, float radius, float halfHeight) noexcept {
        const float r2 = radius * radius;
        const float h = 2.0f * halfHeight;
        const float vCyl = cyskalyr::kPi * r2 * h;
        const float vSph = (4.0f / 3.0f) * cyskalyr::kPi * r2 * radius;
        const float vTot = vCyl + vSph;
        if (vTot <= 1e-6f) { // cm^3
            return sphere(mass, (cyskalyr::max)(radius, 1.0f));
        }
        const float mCyl = mass * (vCyl / vTot);
        const float mSph = mass * (vSph / vTot);
        const float iz = mCyl * 0.5f * r2 + mSph * 0.4f * r2;
        const float ix = mCyl * (h * h / 12.0f + 0.25f * r2)
                       + mSph * (0.4f * r2 + halfHeight * halfHeight + 0.75f * radius * halfHeight);
        return fromDiagonal({ix, ix, iz});
    }

    /// Cylinder along the Z axis (up), cm and kg.cm^2.
    [[nodiscard]] static InertiaTensor cylinderZ(float mass, float radius, float halfHeight) noexcept {
        const float r2 = radius * radius;
        const float h = 2.0f * halfHeight;
        const float iz = 0.5f * mass * r2;
        const float ix = mass * (3.0f * r2 + h * h) / 12.0f;
        return fromDiagonal({ix, ix, iz});
    }

    /// Inverse of an inertia-like matrix, computed in f64 with a singularity test relative to the largest
    /// element, so that tiny but well-conditioned tensors (a 1 cm pebble) are inverted correctly. The zero
    /// matrix for a singular or non-finite input: a determinant that is not above `singular` times the cube of the
    /// largest element.
    [[nodiscard]] static cyskalyr::Mat3 invert(const cyskalyr::Mat3& m, double singular = 1.0e-10) noexcept {
        const cyskalyr::DMat3 d(m);
        double scale = 0.0;
        for (const cyskalyr::DVec3& column : {d.c0, d.c1, d.c2}) {
            for (const double e : {column.x, column.y, column.z}) {
                const double ae = cyskalyr::abs(e);
                if (!(ae <= 1.0e300)) return cyskalyr::Mat3::zero(); // NaN / inf
                scale = (cyskalyr::max)(ae, scale);
            }
        }
        if (scale == 0.0) return cyskalyr::Mat3::zero();
        if (!(cyskalyr::abs(cyskalyr::determinant(d)) > singular * scale * scale * scale)) {
            return cyskalyr::Mat3::zero();
        }
        return cyskalyr::Mat3(cyskalyr::inverse(d));
    }

    [[nodiscard]] cyskalyr::Mat3 inverse() const noexcept {
        return invert(matrix);
    }

    /// World-space inverse inertia tensor given rotation matrix R and local inverse inertia I_inv.
    [[nodiscard]] static cyskalyr::Mat3 rotateInvInertia(const cyskalyr::Mat3& rot,
                                                         const cyskalyr::Mat3& localInvInertia) noexcept {
        return rot * localInvInertia * cyskalyr::transpose(rot);
    }
};

} // namespace cyphys

#include "cyphys/core/FpStrictEnd.h"
