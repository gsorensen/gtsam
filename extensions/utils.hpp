#pragma once

#include <cmath>

namespace parnav {

inline auto deg2rad(double deg) -> double { return deg * M_PI / 180.0; }

inline auto rad2deg(double rad) -> double { return rad * 180.0 / M_PI; }

/// Smallest signed angle in [-pi, pi), as Fossen MSS ssa.m:
/// mod(angle + pi, 2*pi) - pi. MATLAB mod has the sign of the divisor, but
/// std::fmod has the sign of the dividend, so a negative remainder needs
/// + 2*pi.
inline auto ssa(double angle) -> double {
  double r = std::fmod(angle + M_PI, 2.0 * M_PI);
  if (r < 0.0) r += 2.0 * M_PI;
  return r - M_PI;
}

}  // namespace parnav
