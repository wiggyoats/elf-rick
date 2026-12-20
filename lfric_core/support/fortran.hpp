// Fortran intrinsics as gfortran 15 evaluates them in the lfric_atm reference
// build (-Og, UM physics with -fdefault-real-8), for the ported physics. fipow, frpow, fsign, fmax2, fmin2, fint
// and fmod_int are also callable from device code.
#pragma once

#include <cmath>
#include <cstdint>

#include <Kokkos_Core.hpp>

#include "infrastructure/device_libm.hpp"

namespace lfric::physics {

// x**n with an integer exponent: at -Og gfortran calls libgcc's __powidf2
// (repeated squaring, x^5 = x (x^2 x^2); 1/x^|n| for negative n).
KOKKOS_INLINE_FUNCTION double fipow(double x, int m) {
  unsigned n = m < 0 ? -unsigned(m) : unsigned(m);
  double y = (n % 2) ? x : 1.0;
  while (n >>= 1) {
    x = x * x;
    if (n % 2) y = y * x;
  }
  return m < 0 ? 1.0 / y : y;
}

// x**y with a real exponent: a call to libm's pow, even for y = 2.0 or 0.5
// (the volatile stops GCC folding pow(x, 2.0) into x*x).
KOKKOS_INLINE_FUNCTION double frpow(double x, double y) {
  volatile double e = y;
  return lfric::dlibm::pow(x, static_cast<double>(e));  // glibc's pow on the host and, bit for bit, on the device
}

// SIGN(a, b): |a| with the sign of b (gfortran tests the sign bit of b, so
// -0.0 counts as negative).
KOKKOS_INLINE_FUNCTION double fsign(double a, double b) { return std::signbit(b) ? -std::fabs(a) : std::fabs(a); }
KOKKOS_INLINE_FUNCTION int fsign(int a, int b) { return b >= 0 ? (a >= 0 ? a : -a) : (a >= 0 ? -a : a); }

// MAX / MIN of two reals as gfortran compiles them: the first argument wins
// ties (so MAX(-0.0, 0.0) is -0.0), and a NaN first argument gives the second.
// Not verified against gfortran for every signed-zero/NaN case; if a mismatch
// involves one, check with a small Fortran test program.
KOKKOS_INLINE_FUNCTION double fmax2(double a, double b) { return (b > a || std::isnan(a)) ? b : a; }
KOKKOS_INLINE_FUNCTION double fmin2(double a, double b) { return (b < a || std::isnan(a)) ? b : a; }

// NINT (round half away from zero) and INT (truncation).
inline int fnint(double x) { return int(std::lround(x)); }
KOKKOS_INLINE_FUNCTION int fint(double x) { return int(x); }

// MOD for integers (sign of the first argument, as C++ %).
KOKKOS_INLINE_FUNCTION int fmod_int(int a, int p) { return a % p; }

}  // namespace lfric::physics
