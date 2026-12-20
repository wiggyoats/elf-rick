// Single-precision (real32) versions of the Fortran intrinsics in fortran.hpp, for the UM routines
// that work in real_lsprec (the large-scale precipitation).
#pragma once

#include <cmath>

#include "physics/fortran.hpp"

namespace lfric::physics {

// x**n for real32 x: libgcc __powisf2.
inline float fipow(float x, int m) {
  unsigned n = m < 0 ? -unsigned(m) : unsigned(m);
  float y = (n % 2) ? x : 1.0f;
  while (n >>= 1) {
    x = x * x;
    if (n % 2) y = y * x;
  }
  return m < 0 ? 1.0f / y : y;
}

// x**y for real32 x and y: powf.
inline float frpow(float x, float y) {
  volatile float e = y;
  return std::pow(x, static_cast<float>(e));
}

inline float fsign(float a, float b) { return std::signbit(b) ? -std::fabs(a) : std::fabs(a); }
inline float fmax2(float a, float b) { return (b > a || std::isnan(a)) ? b : a; }
inline float fmin2(float a, float b) { return (b < a || std::isnan(a)) ? b : a; }

}  // namespace lfric::physics
