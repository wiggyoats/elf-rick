// glibc's double-precision expm1 and tanh for kernel code that must give glibc's results bit for bit on a CUDA device
// (an addition to glibc_libm.hpp, which it includes). lfric::glibc_libm::{expm1, tanh} are ports of glibc 2.43's
// s_expm1.c (the x86_64 FMA variant: its polynomial is evaluated in Estrin's scheme, with the FMA contractions read from the
// disassembly of the installed libm's __expm1_fma) and s_tanh.c, checked against the installed libm (lfric_apps tests/libm).
// device_libm_tanh.hpp adds lfric::dlibm::tanh over it.
//
// Derived from the GNU C Library 2.43 (https://www.gnu.org/software/libc/), sysdeps/ieee754/dbl-64/s_expm1.c and s_tanh.c.
// Copyright (C) 1993-2026 Free Software Foundation, Inc. (Sun Microsystems fdlibm origin). LGPL 2.1 or later; see glibc_libm.hpp.
#pragma once

#include "glibc_libm.hpp"

namespace lfric::glibc_libm {

// glibc 2.43 expm1 (x86_64 FMA variant, the Estrin-scheme polynomial) and tanh, bit for bit.
// glibc s_expm1.c __expm1 (the x86_64 FMA variant, whose polynomial is evaluated in Estrin's scheme) and s_tanh.c __tanh
LFRIC_GLIBC_FN double expm1(double x) {
  using namespace detail;
  const double huge = 1.0e+300, tiny = 1.0e-300;
  const double o_threshold = asdouble(0x40862e42fefa39efULL);
  const double ln2_hi = asdouble(0x3fe62e42fee00000ULL), ln2_lo = asdouble(0x3dea39ef35793c76ULL);
  const double invln2 = asdouble(0x3ff71547652b82feULL);
  const double Q1 = asdouble(0xbfa11111111110f4ULL), Q2 = asdouble(0x3f5a01a019fe5585ULL),
               Q3 = asdouble(0xbf14ce199eaadbb7ULL), Q4 = asdouble(0x3ed0cfca86e65239ULL),
               Q5 = asdouble(0xbe8afdb76e09c32dULL);
  std::uint64_t bits = asuint64(x);
  std::uint32_t hx = std::uint32_t(bits >> 32), lx = std::uint32_t(bits);
  const std::uint32_t xsb = hx & 0x80000000u;
  hx &= 0x7fffffffu;
  double hi = 0.0, lo = 0.0, c = 0.0;
  int k = 0;
  if (hx >= 0x4043687Au) {
    if (hx >= 0x40862E42u) {
      if (hx >= 0x7ff00000u) {
        if (((hx & 0xfffffu) | lx) != 0) return x + x;
        return xsb == 0 ? x : -1.0;
      }
      if (x > o_threshold) return huge * huge;
    }
    if (xsb != 0) return tiny - 1.0;
  }
  if (hx > 0x3fd62e42u) {
    if (hx < 0x3FF0A2B2u) {
      if (xsb == 0) { hi = x - ln2_hi; lo = ln2_lo; k = 1; }
      else { hi = x + ln2_hi; lo = -ln2_lo; k = -1; }
    } else {
      k = int(invln2 * x + (xsb == 0 ? 0.5 : -0.5));
      const double t = double(k);
      hi = fma_(-t, ln2_hi, x);
      lo = t * ln2_lo;
    }
    x = hi - lo;
    c = (hi - x) - lo;
  } else if (hx < 0x3c900000u) {
    return x;
  }
  const double hfx = 0.5 * x;
  const double hxs = x * hfx;
  const double A = fma_(hxs, Q3, Q2);
  const double B = fma_(hxs, Q5, Q4);
  const double hxs2 = hxs * hxs;
  const double C = fma_(hxs, Q1, 1.0);
  const double hxs4 = hxs2 * hxs2;
  const double R = fma_(hxs2, A, C);
  const double r1 = fma_(hxs4, B, R);
  const double t = fma_(-r1, hfx, 3.0);
  double e = (r1 - t);
  const double d = fma_(-x, t, 6.0);
  e = e / d;
  e = hxs * e;
  if (k == 0) return x - fma_(e, x, -hxs);
  e = e - c;
  e = fma_(e, x, -c);
  e = e - hxs;
  if (k == -1) return fma_(0.5, x - e, -0.5);
  if (k == 1) {
    if (x < -0.25) return (e - (x + 0.5)) * -2.0;
    return fma_(x - e, 2.0, 1.0);
  }
  std::uint64_t ob;
  double y;
  if (k <= -2 || k > 56) {
    y = 1.0 - (e - x);
    ob = asuint64(y);
    ob = (std::uint64_t(std::uint32_t(std::uint32_t(ob >> 32) + (std::uint32_t(k) << 20))) << 32) | (ob & 0xffffffffu);
    return asdouble(ob) - 1.0;
  }
  if (k < 20) {
    const double t2 = asdouble(std::uint64_t(0x3ff00000u - (0x200000u >> k)) << 32);
    y = t2 - (e - x);
  } else {
    const double t2 = asdouble(std::uint64_t(std::uint32_t((0x3ff - k) << 20)) << 32);
    y = (x - (e + t2)) + 1.0;
  }
  ob = asuint64(y);
  ob = (std::uint64_t(std::uint32_t(std::uint32_t(ob >> 32) + (std::uint32_t(k) << 20))) << 32) | (ob & 0xffffffffu);
  return asdouble(ob);
}

LFRIC_GLIBC_FN double tanh(double x) {
  using namespace detail;
  const double tiny = 1.0e-300;
  std::uint64_t bits = asuint64(x);
  const std::uint32_t jx = std::uint32_t(bits >> 32), lx = std::uint32_t(bits);
  const std::uint32_t ix = jx & 0x7fffffffu;
  double z;
  if (ix >= 0x7ff00000u) return (jx >> 31) == 0 ? 1.0 / x + 1.0 : 1.0 / x - 1.0;
  if (ix < 0x40360000u) {
    if ((ix | lx) == 0) return x;
    if (ix < 0x3c800000u) return x * (1.0 + x);
    const double ax = std::fabs(x);
    if (ix >= 0x3ff00000u) {
      const double t = expm1(2.0 * ax);
      z = 1.0 - 2.0 / (t + 2.0);
    } else {
      const double t = expm1(-2.0 * ax);
      z = -t / (t + 2.0);
    }
  } else {
    z = 1.0 - tiny;
  }
  return (jx >> 31) == 0 ? z : -z;
}

}  // namespace lfric::glibc_libm
