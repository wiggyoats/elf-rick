// Fortran intrinsics as gfortran 15 evaluates them in the lfric_atm reference
// build (-Og, UM physics with -fdefault-real-8), for the ported physics.
#pragma once

#include <cmath>
#include <cstdint>

namespace lfric::physics {

// x**n with an integer exponent: at -Og gfortran calls libgcc's __powidf2
// (repeated squaring, x^5 = x (x^2 x^2); 1/x^|n| for negative n).
inline double fipow(double x, int m) {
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
inline double frpow(double x, double y) {
  volatile double e = y;
  return std::pow(x, static_cast<double>(e));
}

// SIGN(a, b): |a| with the sign of b (gfortran tests the sign bit of b, so
// -0.0 counts as negative).
inline double fsign(double a, double b) { return std::signbit(b) ? -std::fabs(a) : std::fabs(a); }
inline int fsign(int a, int b) { return b >= 0 ? (a >= 0 ? a : -a) : (a >= 0 ? -a : a); }

// MAX / MIN of two reals as gfortran compiles them: the first argument wins
// ties (so MAX(-0.0, 0.0) is -0.0), and a NaN first argument gives the second.
// Not verified against gfortran for every signed-zero/NaN case; if a mismatch
// involves one, check with a small Fortran test program.
inline double fmax2(double a, double b) { return (b > a || std::isnan(a)) ? b : a; }
inline double fmin2(double a, double b) { return (b < a || std::isnan(a)) ? b : a; }

// NINT (round half away from zero) and INT (truncation).
inline int fnint(double x) { return int(std::lround(x)); }
inline int fint(double x) { return int(x); }

// MOD for integers (sign of the first argument, as C++ %).
inline int fmod_int(int a, int p) { return a % p; }

}  // namespace lfric::physics
