#pragma once

/// Cyphys works in Cyngine's frame and unit, the same as every Cyngine library (CySkalyr's convention):
///
///   axes      +X forward, +Y right, +Z up, left-handed (a positive turn about +Z takes +X to +Y);
///   length    1.0 = 1 cm;
///   mass      kg;  time  s;  angles  radians.
///
/// Every derived quantity follows from the centimetre:
///
///   velocity            cm/s                 acceleration       cm/s^2 (gravity: 981)
///   force               kg.cm/s^2 (1 N = 100) impulse           kg.cm/s (1 N.s = 100)
///   torque              kg.cm^2/s^2 (1 N.m = 10^4)              angular impulse  kg.cm^2/s
///   moment of inertia   kg.cm^2 (10^4 times the value in kg.m^2)
///   density             kg/cm^3 (water: 10^-3; 1 kg/m^3 = 10^-6)
///   stiffness           kg/s^2 (N/m and kg.cm/s^2 per cm are the same number)
///   damping             kg/s
///   angular velocity    rad/s; frequency Hz; damping ratios, friction and restitution have no unit.
///
/// A triangle's front face is the side its normal cross(b - a, c - a) points to: outward for a closed
/// mesh, upward for ground. Seen from the front, its vertices turn clockwise (left-handed frame).

namespace cyphys {

/// Standard gravity, cm/s^2 (9.81 m/s^2). The default gravity is (0, 0, -kStandardGravity).
inline constexpr float kStandardGravity = 981.0f;

/// One micrometre, in cm: a length below it is treated as no length (degenerate geometry).
inline constexpr float kLengthEpsilon = 1.0e-4f;

/// kLengthEpsilon squared, cm^2: the same test on a squared length.
inline constexpr float kLengthSqEpsilon = 1.0e-8f;

} // namespace cyphys
