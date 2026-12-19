// Device (and host) versions of glibc's double-precision libm routines that reproduce glibc's results bit for bit.
//
// Why: CUDA's exp, log, pow, sin, cos and acos differ from glibc's in the last bits, so a CUDA build had to run the kernels
// that call them on the host (`host_libm`). These routines are glibc 2.43's own algorithms, with the FMA contractions
// the x86_64 `-mfma -mavx2` ifunc variants (`__exp_fma`, `__log_fma`, `__pow_fma`, ...) make (read from GCC's optimized
// tree dump of the glibc source and then checked against the installed libm), written as explicit fma() calls so they do
// not depend on the compiler's contraction. They must be compiled with contraction off (nvcc --fmad=false; host:
// -ffp-contract=off), as the rest of the port is.
//
// Derived from the GNU C Library 2.43 (https://www.gnu.org/software/libc/), files in sysdeps/ieee754/dbl-64/:
//   e_exp.c, e_exp_data.c   exp
//   e_log.c, e_log_data.c   log
//   e_pow.c, e_pow_log_data.c  pow (and its log_inline / exp_inline)
//   s_sin.c, usncs.h, dla.h, sincostab.c, branred.c, branred.h  sin, cos
//   e_asin.c, e_acos.c, uasncs.h, asincos.tbl, root.tbl, powtwo.tbl  asin, acos
//   s_atan.c, atnat.h, uatan.tbl  atan;  e_atan2.c, atnat2.h  atan2;  s_tan.c, utan.h, utan.tbl  tan
//   e_log10.c  log10
// and in sysdeps/ieee754/flt-32/ (single precision): e_expf.c, e_logf.c, e_powf.c, s_tanf.c, e_exp2f_data.c, e_logf_data.c, e_powf_log2_data.c
//   expf, logf, powf, tanf
// Copyright (C) 2018-2026 Free Software Foundation, Inc.
// This file is part of the GNU C Library and is distributed under the GNU Lesser General Public License as published by
// the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version. It is
// distributed WITHOUT ANY WARRANTY; see <https://www.gnu.org/licenses/>.
// Changes: C++ templates-free transcription for CUDA device code; errno and floating-point exception side effects
// removed (values only); the FMA-capable code paths are the ones kept.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstring>

#if defined(__CUDACC__)
#define LFRIC_GLIBC_FN __device__ inline  // device only: the tables are __device__ data (host code uses the host libm)
#define LFRIC_GLIBC_TABLE static __device__ const
#else
#define LFRIC_GLIBC_FN inline
#define LFRIC_GLIBC_TABLE static const
#endif

#include "glibc_libm_tables.hpp"

namespace lfric::glibc_libm {
namespace detail {

LFRIC_GLIBC_FN std::uint64_t asuint64(double f) {
  std::uint64_t i;
  std::memcpy(&i, &f, sizeof i);
  return i;
}
LFRIC_GLIBC_FN double asdouble(std::uint64_t i) {
  double f;
  std::memcpy(&f, &i, sizeof f);
  return f;
}
LFRIC_GLIBC_FN double fma_(double a, double b, double c) { return std::fma(a, b, c); }
LFRIC_GLIBC_FN std::uint32_t top12(double x) { return static_cast<std::uint32_t>(asuint64(x) >> 52); }

LFRIC_GLIBC_FN double oflow(std::uint32_t sign) { return sign ? -HUGE_VAL : HUGE_VAL; }
LFRIC_GLIBC_FN double uflow(std::uint32_t sign) { return sign ? -0.0 : 0.0; }
LFRIC_GLIBC_FN double divzero(std::uint32_t sign) { return sign ? -HUGE_VAL : HUGE_VAL; }
// x86's default NaN (sign bit set) for invalid operations; a NaN input comes back quieted.
LFRIC_GLIBC_FN double invalid(double x) {
  if (x != x) return asdouble(asuint64(x) | 0x0008000000000000ull);
  return asdouble(0xfff8000000000000ull);
}

constexpr double exp_invln2N = 0x1.71547652b82fep0 * 128;
constexpr double exp_negln2hiN = -0x1.62e42fefa0000p-8;
constexpr double exp_negln2loN = -0x1.cf79abc9e3b3ap-47;
constexpr double exp_shift = 0x1.8p52;
constexpr double log_ln2hi = 0x1.62e42fefa3800p-1;
constexpr double log_ln2lo = 0x1.ef35793c76730p-45;
constexpr double pow_ln2hi = 0x1.62e42fefa3800p-1;
constexpr double pow_ln2lo = 0x1.ef35793c76730p-45;

// glibc e_exp.c specialcase (scale*(1+tmp) near overflow / underflow)
LFRIC_GLIBC_FN double exp_specialcase(double tmp, std::uint64_t sbits, std::uint64_t ki) {
  double scale, y;
  if ((ki & 0x80000000) == 0) {
    sbits -= 1009ull << 52;
    scale = asdouble(sbits);
    y = 0x1p1009 * fma_(tmp, scale, scale);
    return y;
  }
  sbits += 1022ull << 52;
  scale = asdouble(sbits);
  const double st = scale * tmp;  // not fused: also used below
  y = scale + st;
  if (y < 1.0) {
    double hi, lo;
    lo = (scale - y) + st;
    hi = 1.0 + y;
    lo = ((1.0 - hi) + y) + lo;
    y = (hi + lo) - 1.0;
    if (y == 0.0) y = 0.0;
  }
  y = 0x1p-1022 * y;
  return y;
}

}  // namespace detail

// glibc e_exp.c __exp (fma variant)
LFRIC_GLIBC_FN double exp(double x) {
  using namespace detail;
  std::uint32_t abstop = top12(x) & 0x7ff;
  if (abstop - top12(0x1p-54) >= top12(512.0) - top12(0x1p-54)) {
    if (abstop - top12(0x1p-54) >= 0x80000000u) return 1.0 + x;
    if (abstop >= top12(1024.0)) {
      if (asuint64(x) == asuint64(-HUGE_VAL)) return 0.0;
      if (abstop >= top12(HUGE_VAL)) return 1.0 + x;
      if (asuint64(x) >> 63) return uflow(0);
      return oflow(0);
    }
    abstop = 0;
  }
  double kd = fma_(exp_invln2N, x, exp_shift);
  const std::uint64_t ki = asuint64(kd);
  kd -= exp_shift;
  const double r = fma_(exp_negln2loN, kd, fma_(exp_negln2hiN, kd, x));
  const std::uint64_t idx = 2 * (ki % 128);
  const std::uint64_t top = ki << (52 - 7);
  const double tail = asdouble(exp_tab[idx]);
  const std::uint64_t sbits = exp_tab[idx + 1] + top;
  const double r2 = r * r;
  const double tmp = fma_(r2 * r2, fma_(exp_poly[3], r, exp_poly[2]), fma_(fma_(exp_poly[1], r, exp_poly[0]), r2, r + tail));
  if (abstop == 0) return exp_specialcase(tmp, sbits, ki);
  const double scale = asdouble(sbits);
  return fma_(tmp, scale, scale);
}

// glibc e_log.c __log (fma variant)
LFRIC_GLIBC_FN double log(double x) {
  using namespace detail;
  std::uint64_t ix = asuint64(x);
  const std::uint32_t top = static_cast<std::uint32_t>(ix >> 48);
  constexpr std::uint64_t LO = 0x3fee000000000000ull;  // asuint64(1.0 - 0x1p-4)
  constexpr std::uint64_t HI = 0x3ff1090000000000ull;  // asuint64(1.0 + 0x1.09p-4)
  if (ix - LO < HI - LO) {
    if (ix == 0x3ff0000000000000ull) return 0;
    const double r = x - 1.0;
    const double r2 = r * r;
    const double r3 = r * r2;
    const double* B = log_poly1;
    const double a = fma_(B[3], r2, fma_(B[2], r, B[1]));
    const double b = fma_(B[6], r2, fma_(B[5], r, B[4]));
    const double c = fma_(B[10], r3, fma_(B[9], r2, fma_(B[8], r, B[7])));
    const double p = fma_(fma_(c, r3, b), r3, a);
    const double rhi = fma_(r, -134217728.0, fma_(r, 134217728.0, r));
    const double rlo = r - rhi;
    const double rr = rhi * rhi;
    const double hi = fma_(rr, B[0], r);
    const double lo3 = fma_(rr, B[0], r - hi);
    const double lo = fma_(B[0] * rlo, r + rhi, lo3);
    const double y = fma_(p, r3, lo);
    return hi + y;
  }
  if (top - 0x0010 >= 0x7ff0 - 0x0010) {
    if (ix * 2 == 0) return divzero(1);
    if (ix == 0x7ff0000000000000ull) return x;
    if ((top & 0x8000) || (top & 0x7ff0) == 0x7ff0) return invalid(x);
    ix = asuint64(x * 0x1p52);
    ix -= 52ull << 52;
  }
  constexpr std::uint64_t OFF = 0x3fe6000000000000ull;
  const std::uint64_t tmp = ix - OFF;
  const int i = static_cast<int>((tmp >> (52 - 7)) % 128);
  const int k = static_cast<int>(static_cast<std::int64_t>(tmp) >> 52);
  const std::uint64_t iz = ix - (tmp & (0xfffull << 52));
  const double invc = log_tab[2 * i];
  const double logc = log_tab[2 * i + 1];
  const double z = asdouble(iz);
  const double r = fma_(z, invc, -1.0);
  const double kd = static_cast<double>(k);
  const double w = fma_(kd, log_ln2hi, logc);
  const double hi = w + r;
  const double lo = fma_(kd, log_ln2lo, (w - hi) + r);
  const double r2 = r * r;
  const double* A = log_poly;
  const double t = fma_(fma_(A[4], r, A[3]), r2, fma_(A[2], r, A[1]));
  return fma_(r * r2, t, fma_(A[0], r2, lo)) + hi;
}

namespace detail {

// glibc e_pow.c log_inline: y + tail = log(x) with extra precision
LFRIC_GLIBC_FN double pow_log_inline(std::uint64_t ix, double* tail) {
  constexpr std::uint64_t OFF = 0x3fe6955500000000ull;
  const std::uint64_t tmp = ix - OFF;
  const int i = static_cast<int>((tmp >> (52 - 7)) % 128);
  const int k = static_cast<int>(static_cast<std::int64_t>(tmp) >> 52);
  const std::uint64_t iz = ix - (tmp & (0xfffull << 52));
  const double z = asdouble(iz);
  const double kd = static_cast<double>(k);
  const double invc = pow_log_tab[3 * i];
  const double logc = pow_log_tab[3 * i + 1];
  const double logctail = pow_log_tab[3 * i + 2];
  const double r = fma_(z, invc, -1.0);
  const double t1 = fma_(kd, pow_ln2hi, logc);
  const double t2 = r + t1;
  const double lo1 = fma_(kd, pow_ln2lo, logctail);
  const double lo2 = r + (t1 - t2);
  const double* A = pow_log_poly;
  const double ar = r * A[0];
  const double ar2 = r * ar;
  const double ar3 = r * ar2;
  const double hi = t2 + ar2;
  const double lo3 = fma_(r, ar, -ar2);
  const double lo4 = ar2 + (t2 - hi);
  const double p0 = fma_(r, A[2], A[1]);
  const double p1 = fma_(r, A[4], A[3]);
  const double p2 = fma_(r, A[6], A[5]);
  const double p = fma_(ar2, fma_(ar2, p2, p1), p0);
  const double lo = fma_(ar3, p, lo4 + (lo3 + (lo1 + lo2)));
  const double y = hi + lo;
  *tail = lo + (hi - y);
  return y;
}

LFRIC_GLIBC_FN double pow_specialcase(double tmp, std::uint64_t sbits, std::uint64_t ki) {
  double scale, y;
  if ((ki & 0x80000000) == 0) {
    sbits -= 1009ull << 52;
    scale = asdouble(sbits);
    y = fma_(tmp, scale, scale);
    return y * 0x1p1009;
  }
  sbits += 1022ull << 52;
  scale = asdouble(sbits);
  const double st = tmp * scale;
  y = scale + st;
  if (std::fabs(y) < 1.0) {
    double one = 1.0;
    if (y < 0.0) one = -1.0;
    double lo = (scale - y) + st;
    const double hi = one + y;
    lo = ((one - hi) + y) + lo;
    y = (hi + lo) - one;
    if (y == 0.0) y = asdouble(sbits & 0x8000000000000000ull);
  }
  return 0x1p-1022 * y;
}

LFRIC_GLIBC_FN double pow_exp_inline(double x, double xtail, std::uint32_t sign_bias) {
  std::uint32_t abstop = top12(x) & 0x7ff;
  if (abstop - top12(0x1p-54) >= top12(512.0) - top12(0x1p-54)) {
    if (abstop - top12(0x1p-54) >= 0x80000000u) {
      const double one = 1.0 + x;
      return sign_bias ? -one : one;
    }
    if (abstop >= top12(1024.0)) {
      if (asuint64(x) >> 63) return uflow(sign_bias);
      return oflow(sign_bias);
    }
    abstop = 0;
  }
  double kd = fma_(x, exp_invln2N, exp_shift);
  const std::uint64_t ki = asuint64(kd);
  kd -= exp_shift;
  double r = fma_(kd, exp_negln2loN, fma_(kd, exp_negln2hiN, x));
  r = xtail + r;
  const std::uint64_t idx = 2 * (ki % 128);
  const std::uint64_t top = (ki + sign_bias) << (52 - 7);
  const double tail = asdouble(exp_tab[idx]);
  const std::uint64_t sbits = top + exp_tab[idx + 1];
  const double r2 = r * r;
  const double tmp = fma_(r2 * r2, fma_(r, exp_poly[3], exp_poly[2]), fma_(r2, fma_(r, exp_poly[1], exp_poly[0]), r + tail));
  if (abstop == 0) return pow_specialcase(tmp, sbits, ki);
  const double scale = asdouble(sbits);
  return fma_(tmp, scale, scale);
}

// 0 if not int, 1 if odd int, 2 if even int (iy: bits of a non-zero finite value)
LFRIC_GLIBC_FN int checkint(std::uint64_t iy) {
  const int e = static_cast<int>(iy >> 52 & 0x7ff);
  if (e < 0x3ff) return 0;
  if (e > 0x3ff + 52) return 2;
  if (iy & ((1ull << (0x3ff + 52 - e)) - 1)) return 0;
  if (iy & (1ull << (0x3ff + 52 - e))) return 1;
  return 2;
}

LFRIC_GLIBC_FN int zeroinfnan(std::uint64_t i) { return 2 * i - 1 >= 2 * 0x7ff0000000000000ull - 1; }

LFRIC_GLIBC_FN int issignaling(double x) {
  const std::uint64_t u = asuint64(x);
  return (u & 0x7ff8000000000000ull) == 0x7ff0000000000000ull && (u & 0x0007ffffffffffffull) != 0;
}

}  // namespace detail

// glibc e_pow.c __pow (fma variant)
LFRIC_GLIBC_FN double pow(double x, double y) {
  using namespace detail;
  std::uint32_t sign_bias = 0;
  std::uint64_t ix = asuint64(x), iy = asuint64(y);
  std::uint32_t topx = top12(x), topy = top12(y);
  constexpr std::uint64_t ONE = 0x3ff0000000000000ull, INF = 0x7ff0000000000000ull;
  if (topx - 0x001 >= 0x7ff - 0x001 || (topy & 0x7ff) - 0x3be >= 0x43e - 0x3be) {
    if (zeroinfnan(iy)) {
      if (2 * iy == 0) return issignaling(x) ? x + y : 1.0;
      if (ix == ONE) return issignaling(y) ? x + y : 1.0;
      if (2 * ix > 2 * INF || 2 * iy > 2 * INF) return x + y;
      if (2 * ix == 2 * ONE) return 1.0;
      if ((2 * ix < 2 * ONE) == !(iy >> 63)) return 0.0;
      return y * y;
    }
    if (zeroinfnan(ix)) {
      double x2 = x * x;
      if ((ix >> 63) && checkint(iy) == 1) {
        x2 = -x2;
        sign_bias = 1;
      }
      if (2 * ix == 0 && (iy >> 63)) return divzero(sign_bias);
      return (iy >> 63) ? 1 / x2 : x2;
    }
    if (ix >> 63) {
      const int yint = checkint(iy);
      if (yint == 0) return invalid(x);
      if (yint == 1) sign_bias = 0x800 << 7;
      ix &= 0x7fffffffffffffffull;
      topx &= 0x7ff;
    }
    if ((topy & 0x7ff) - 0x3be >= 0x43e - 0x3be) {
      if (ix == ONE) return 1.0;
      if ((topy & 0x7ff) < 0x3be) return ix > ONE ? 1.0 + y : 1.0 - y;
      return (ix > ONE) == (topy < 0x800) ? oflow(0) : uflow(0);
    }
    if (topx == 0) {
      ix = asuint64(x * 0x1p52);
      ix &= 0x7fffffffffffffffull;
      ix -= 52ull << 52;
    }
  }
  double lo;
  const double hi = pow_log_inline(ix, &lo);
  const double ehi = y * hi;
  const double elo = fma_(y, lo, fma_(y, hi, -ehi));
  return pow_exp_inline(ehi, elo, sign_bias);
}

namespace detail {

// ---- sin / cos: glibc s_sin.c (IBM Accurate Mathematical Library), branred.c ----
constexpr double s1 = -0x1.5555555555555p-3, s2 = 0x1.1111111110ECEp-7, s3 = -0x1.A01A019DB08B8p-13,
                 s4 = 0x1.71DE27B9A7ED9p-19, s5 = -0x1.ADDFFC2FCDF59p-26;
constexpr double sn_big = 0x1.8000000000000p45;
constexpr double hp0 = 0x1.921FB54442D18p0, hp1 = 0x1.1A62633145C07p-54;
constexpr double mp1 = 0x1.921FB58000000p0, mp2 = -0x1.DDE973C000000p-27;
constexpr double pp3 = -0x1.CB3B398000000p-55, pp4 = -0x1.d747f23e32ed7p-83;
constexpr double hpinv = 0x1.45F306DC9C883p-1, toint = 0x1.8000000000000p52;
constexpr double sn3 = -1.66666666666664880952546298448555E-01, sn5 = 8.33333214285722277379541354343671E-03,
                 cs2 = 4.99999999999999999999950396842453E-01, cs4 = -4.16666666666664434524222570944589E-02,
                 cs6 = 1.38888874007937613028114285595617E-03;

LFRIC_GLIBC_FN double fabs_(double x) { return std::fabs(x); }
LFRIC_GLIBC_FN double copysign_(double x, double y) { return std::copysign(x, y); }

LFRIC_GLIBC_FN std::uint32_t lo32(double x) { return static_cast<std::uint32_t>(asuint64(x)); }
LFRIC_GLIBC_FN std::uint32_t hi32(double x) { return static_cast<std::uint32_t>(asuint64(x) >> 32); }

LFRIC_GLIBC_FN void sincos_lookup(double u, double& sn, double& ssn, double& cs, double& ccs) {
  const int k = static_cast<int>(lo32(u) << 2);
  sn = asdouble(sincos_tab[k]);
  ssn = asdouble(sincos_tab[k + 1]);
  cs = asdouble(sincos_tab[k + 2]);
  ccs = asdouble(sincos_tab[k + 3]);
}

LFRIC_GLIBC_FN double do_cos(double x, double dx) {
  if (x < 0) dx = -dx;
  const double u = sn_big + fabs_(x);
  x = (fabs_(x) - (u - sn_big)) + dx;
  const double xx = x * x;
  const double x3 = x * xx;
  const double s = fma_(x3, fma_(xx, sn5, sn3), x);
  const double c = xx * fma_(xx, fma_(xx, cs6, cs4), cs2);
  double sn, ssn, cs, ccs;
  sincos_lookup(u, sn, ssn, cs, ccs);
  const double cor = fma_(-s, sn, fma_(-c, cs, fma_(-s, ssn, ccs)));
  return cs + cor;
}

LFRIC_GLIBC_FN double do_sin(double x, double dx) {
  const double xold = x;
  if (fabs_(x) < 0.126) {
    const double xx = x * x;
    const double P = fma_(xx, fma_(xx, fma_(xx, fma_(xx, s5, s4), s3), s2), s1);
    const double t = fma_(xx, fma_(P, x, -(0.5 * dx)), dx);
    return x + t;
  }
  if (x <= 0) dx = -dx;
  const double u = sn_big + fabs_(x);
  x = fabs_(x) - (u - sn_big);
  const double xx = x * x;
  const double x3 = x * xx;
  const double s = x + fma_(x3, fma_(xx, sn5, sn3), dx);
  const double c = fma_(x, dx, xx * fma_(xx, fma_(xx, cs6, cs4), cs2));
  double sn, ssn, cs, ccs;
  sincos_lookup(u, sn, ssn, cs, ccs);
  const double cor = fma_(s, cs, fma_(-c, sn, fma_(s, ccs, ssn)));
  return copysign_(sn + cor, xold);
}

LFRIC_GLIBC_FN int reduce_sincos(double x, double* a, double* da) {
  const double t = fma_(x, hpinv, toint);
  const double xn = t - toint;
  const double y = fma_(-xn, mp2, fma_(-xn, mp1, x));
  const int n = static_cast<int>(lo32(t) & 3);
  const double t2 = fma_(-xn, pp3, y);
  double db = fma_(-xn, pp3, y - t2);
  const double b = fma_(-xn, pp4, t2);
  db += fma_(-xn, pp4, t2 - b);
  *a = b;
  *da = db;
  return n;
}

// glibc branred.c (compiled there without FMA contraction): x = n*pi/2 + (a + aa), returns n mod 4
LFRIC_GLIBC_FN int branred(double x, double* a, double* aa) {
  constexpr double t576 = 0x1p576, tm600 = 0x1p-600, tm24 = 0x1p-24, big = 0x1.8p52, big1 = 0x1.8p54;
  constexpr double bmp2 = -0x1.dde9740000000p-27;
  constexpr double split = 134217729.0;
  double r[6], s, t, sum, b, bb, sum1, sum2, b1, bb1, b2, bb2, x1, x2;
  x *= tm600;
  t = x * split;
  x1 = t - (t - x);
  x2 = x - x1;
  sum = 0;
  int k = static_cast<int>((asuint64(x1) >> 52) & 2047);
  k = (k - 450) / 24;
  if (k < 0) k = 0;
  double gor = asdouble(asuint64(t576) - (static_cast<std::uint64_t>(k * 24) << 52));
  for (int i = 0; i < 6; i++) {
    r[i] = x1 * toverp[k + i] * gor;
    gor *= tm24;
  }
  for (int i = 0; i < 3; i++) {
    s = (r[i] + big) - big;
    sum += s;
    r[i] -= s;
  }
  t = 0;
  for (int i = 0; i < 6; i++) t += r[5 - i];
  bb = (((((r[0] - t) + r[1]) + r[2]) + r[3]) + r[4]) + r[5];
  s = (t + big) - big;
  sum += s;
  t -= s;
  b = t + bb;
  bb = (t - b) + bb;
  s = (sum + big1) - big1;
  sum -= s;
  b1 = b;
  bb1 = bb;
  sum1 = sum;
  sum = 0;

  k = static_cast<int>((asuint64(x2) >> 52) & 2047);
  k = (k - 450) / 24;
  if (k < 0) k = 0;
  gor = asdouble(asuint64(t576) - (static_cast<std::uint64_t>(k * 24) << 52));
  for (int i = 0; i < 6; i++) {
    r[i] = x2 * toverp[k + i] * gor;
    gor *= tm24;
  }
  for (int i = 0; i < 3; i++) {
    s = (r[i] + big) - big;
    sum += s;
    r[i] -= s;
  }
  t = 0;
  for (int i = 0; i < 6; i++) t += r[5 - i];
  bb = (((((r[0] - t) + r[1]) + r[2]) + r[3]) + r[4]) + r[5];
  s = (t + big) - big;
  sum += s;
  t -= s;
  b = t + bb;
  bb = (t - b) + bb;
  s = (sum + big1) - big1;
  sum -= s;
  b2 = b;
  bb2 = bb;
  sum2 = sum;

  sum = sum1 + sum2;
  b = b1 + b2;
  bb = (fabs_(b1) > fabs_(b2)) ? (b1 - b) + b2 : (b2 - b) + b1;
  if (b > 0.5) {
    b -= 1.0;
    sum += 1.0;
  } else if (b < -0.5) {
    b += 1.0;
    sum -= 1.0;
  }
  s = b + (bb + bb1 + bb2);
  t = ((b - s) + bb) + (bb1 + bb2);
  b = s * split;
  const double t1 = b - (b - s);
  const double t2 = s - t1;
  b = s * hp0;
  bb = (((t1 * mp1 - b) + t1 * bmp2) + t2 * mp1) + (t2 * bmp2 + s * hp1 + t * hp0);
  s = b + bb;
  t = (b - s) + bb;
  *a = s;
  *aa = t;
  return static_cast<int>(sum) & 3;
}

LFRIC_GLIBC_FN double do_sincos(double a, double da, int n) {
  const double r = (n & 1) ? do_cos(a, da) : do_sin(a, da);
  return (n & 2) ? -r : r;
}

}  // namespace detail

// glibc s_sin.c __sin (fma variant)
LFRIC_GLIBC_FN double sin(double x) {
  using namespace detail;
  const std::uint32_t k = hi32(x) & 0x7fffffffu;
  if (k < 0x3e500000) return x;
  if (k < 0x3feb6000) return do_sin(x, 0);
  if (k < 0x400368fd) {
    const double t = hp0 - fabs_(x);
    return copysign_(do_cos(t, hp1), x);
  }
  double a, da;
  if (k < 0x419921FB) {
    const int n = reduce_sincos(x, &a, &da);
    return do_sincos(a, da, n);
  }
  if (k < 0x7ff00000) {
    const int n = branred(x, &a, &da);
    return do_sincos(a, da, n);
  }
  return invalid(x);
}

// glibc s_sin.c __cos (fma variant)
LFRIC_GLIBC_FN double cos(double x) {
  using namespace detail;
  const std::uint32_t k = hi32(x) & 0x7fffffffu;
  if (k < 0x3e400000) return 1.0;
  if (k < 0x3feb6000) return do_cos(x, 0);
  double a, da;
  if (k < 0x400368fd) {
    const double y = hp0 - fabs_(x);
    a = y + hp1;
    da = (y - a) + hp1;
    return do_sin(a, da);
  }
  if (k < 0x419921FB) {
    const int n = reduce_sincos(x, &a, &da);
    return do_sincos(a, da, n + 1);
  }
  if (k < 0x7ff00000) {
    const int n = branred(x, &a, &da);
    return do_sincos(a, da, n + 1);
  }
  return invalid(x);
}

namespace detail {

// ---- acos: glibc e_asin.c __ieee754_acos (IBM Accurate Mathematical Library) ----
LFRIC_GLIBC_FN double asncs(int i) { return asdouble(asncs_tab[i]); }

// Table-driven branch: xx = |x| - a[n]; result = (hp0 -/+ a[n+K+2]) + (hp1 -/+ (a[n+1]*xx + (xx*xx*poly + a[n+K+1])))
LFRIC_GLIBC_FN double acos_table(double x, bool pos, int n, int K) {
  const double xx = pos ? x - asncs(n) : -x - asncs(n);
  double acc = asncs(n + K);
  for (int j = K - 1; j >= 2; --j) acc = fma_(acc, xx, asncs(n + j));
  const double p = fma_(xx * xx, acc, asncs(n + K + 1));
  const double t = fma_(asncs(n + 1), xx, p);
  const double y = pos ? hp0 - asncs(n + K + 2) : hp0 + asncs(n + K + 2);
  const double tt = pos ? hp1 - t : hp1 + t;
  return y + tt;
}

}  // namespace detail

// glibc e_asin.c __ieee754_acos (fma variant); |x| > 1 gives NaN
LFRIC_GLIBC_FN double acos(double x) {
  using namespace detail;
  constexpr double f1 = 1.66666666666664110590506577996662E-01, f2 = 7.50000000026122686814431784722623E-02,
                   f3 = 4.46428561421059750978517350006940E-02, f4 = 3.03821268582119319911193410625235E-02,
                   f5 = 2.23551211026525610742786300334557E-02, f6 = 1.81382903404565056280372531963613E-02;
  constexpr double rt0 = 9.99999999859990725855365213134618E-01, rt1 = 4.99999999495955425917856814202739E-01,
                   rt2 = 3.75017500867345182581453026130850E-01, rt3 = 3.12523626554518656309172508769531E-01;
  constexpr double t27 = 134217728.0;
  const std::int32_t m = static_cast<std::int32_t>(hi32(x));
  const std::uint32_t k = static_cast<std::uint32_t>(m) & 0x7fffffffu;
  const bool pos = m > 0;
  if (k < 0x3c880000) return hp0;
  if (k < 0x3fc00000) {
    const double x2 = x * x;
    const double P = fma_(fma_(fma_(fma_(fma_(x2, f6, f5), x2, f4), x2, f3), x2, f2), x2, f1);
    const double r = hp0 - x;
    const double cor = fma_(-P, x * x2, ((hp0 - r) - x) + hp1);
    return r + cor;
  }
  if (k < 0x3fe00000) {
    const int n = k < 0x3fd00000 ? static_cast<int>(11 * ((k & 0x000fffffu) >> 15)) : static_cast<int>(11 * ((k & 0x000fffffu) >> 14) + 352);
    return acos_table(x, pos, n, 6);
  }
  if (k < 0x3fe80000) return acos_table(x, pos, 1056 + static_cast<int>((k & 0x000fe000u) >> 11) * 3, 7);
  if (k < 0x3fed8000) return acos_table(x, pos, 992 + static_cast<int>((k & 0x000fe000u) >> 13) * 13, 8);
  if (k < 0x3fee8000) return acos_table(x, pos, 884 + static_cast<int>((k & 0x000fe000u) >> 13) * 14, 9);
  if (k < 0x3fef0000) return acos_table(x, pos, 768 + static_cast<int>((k & 0x000fe000u) >> 13) * 15, 10);
  if (k < 0x3ff00000) {
    const double z = 0.5 * (pos ? 1.0 - x : 1.0 + x);
    const std::uint32_t kz = hi32(z);
    double t = inroot[(kz & 0x001fffffu) >> 14] * powtwo[511 - (kz >> 21)];
    const double r = fma_(-(t * t), z, 1.0);
    t = fma_(fma_(fma_(r, rt3, rt2), r, rt1), r, rt0) * t;
    const double c = z * t;
    const double th = fma_(-(t * 0.5), c, 1.5);
    const double e = fma_(c, t27, c);
    const double y = fma_(-c, t27, e);
    const double cc = fma_(-y, y, z) / fma_(th, c, y);
    const double p = fma_(fma_(fma_(fma_(fma_(z, f6, f5), z, f4), z, f3), z, f2), z, f1) * z;
    const double yc = p * (y + cc);
    if (!pos) {
      const double cor = (hp1 - cc) - yc;
      const double res1 = hp0 - y;
      const double res = cor + res1;
      return res + res;
    }
    const double cor = cc + yc;
    const double res = y + cor;
    return res + res;
  }
  if (k == 0x3ff00000 && lo32(x) == 0) return pos ? 0.0 : 2.0 * hp0;
  return invalid(x);
}

namespace detail {

LFRIC_GLIBC_FN double cij(int i, int j) { return asdouble(atan_cij[i * 7 + j]); }
LFRIC_GLIBC_FN double xfg(int i, int j) { return asdouble(tan_xfg[i * 4 + j]); }

}  // namespace detail

// glibc s_atan.c __atan (fma variant)
LFRIC_GLIBC_FN double atan(double x) {
  using namespace detail;
  const std::int32_t ux = static_cast<std::int32_t>(hi32(x));
  const std::int32_t dx = static_cast<std::int32_t>(lo32(x));
  if (((ux & 0x7ff00000) == 0x7ff00000) && (((ux & 0x000fffff) | dx) != 0)) return x + x;
  constexpr double TWO52 = 0x1.0p52;
  const double u = (x < 0) ? -x : x;
  if (u < atan_c) {
    if (u < atan_b) {
      if (u < atan_a) return x;
      const double v = x * x;
      double yy = fma_(v, atan_d13, atan_d11);
      yy = fma_(v, yy, atan_d9);
      yy = fma_(v, yy, atan_d7);
      yy = fma_(v, yy, atan_d5);
      yy = fma_(v, yy, atan_d3);
      return fma_(x * v, yy, x);
    }
    int i = static_cast<int>(fma_(u, 256.0, TWO52) - TWO52);
    i -= 16;
    const double z = u - cij(i, 0);
    double yy = fma_(cij(i, 6), z, cij(i, 5));
    yy = fma_(z, yy, cij(i, 4));
    yy = fma_(z, yy, cij(i, 3));
    yy = fma_(z, yy, cij(i, 2));
    const double y = fma_(z, yy, cij(i, 1));
    return copysign_(y, x);
  }
  if (u < atan_d) {
    const double w = 1 / u;
    const double t1 = w * u;
    const double t2 = fma_(w, u, -t1);
    const double q = (1 - t1) - t2;
    int i = static_cast<int>(fma_(w, 256.0, TWO52) - TWO52);
    i -= 16;
    const double z = fma_(q, w, w - cij(i, 0));
    double yy = fma_(cij(i, 6), z, cij(i, 5));
    yy = fma_(z, yy, cij(i, 4));
    yy = fma_(z, yy, cij(i, 3));
    yy = fma_(z, yy, cij(i, 2));
    yy = fma_(-z, yy, atan_hpi1);
    const double t1b = atan_hpi - cij(i, 1);
    return copysign_(yy + t1b, x);
  }
  if (u < atan_e) {
    const double w = 1 / u;
    const double v = w * w;
    const double t1 = w * u;
    const double t2 = fma_(w, u, -t1);
    double yy = fma_(v, atan_d13, atan_d11);
    yy = fma_(v, yy, atan_d9);
    yy = fma_(v, yy, atan_d7);
    yy = fma_(v, yy, atan_d5);
    yy = fma_(v, yy, atan_d3);
    const double wv = w * v;
    const double q = (1 - t1) - t2;
    const double t3 = atan_hpi - w;
    const double cor = (atan_hpi - t3) - w;
    const double s52 = cor + atan_hpi1;
    const double s53 = fma_(-q, w, s52);
    yy = fma_(-wv, yy, s53);
    return copysign_(t3 + yy, x);
  }
  return x > 0 ? atan_hpi : atan_mhpi;
}

// glibc e_atan2.c __ieee754_atan2 (fma variant)
LFRIC_GLIBC_FN double atan2(double y, double x) {
  using namespace detail;
  constexpr double TWO52 = 0x1.0p52;
  constexpr int ep = 59768832, em = -59768832;
  const std::int32_t ux = static_cast<std::int32_t>(hi32(x)), dx = static_cast<std::int32_t>(lo32(x));
  if ((ux & 0x7ff00000) == 0x7ff00000 && (((ux & 0x000fffff) | dx) != 0)) return x + y;
  const std::int32_t uy = static_cast<std::int32_t>(hi32(y)), dy = static_cast<std::int32_t>(lo32(y));
  if ((uy & 0x7ff00000) == 0x7ff00000 && (((uy & 0x000fffff) | dy) != 0)) return y + y;
  if (uy == 0x00000000) {
    if (dy == 0) return (ux & 0x80000000) == 0 ? 0.0 : atan2_opi;
  } else if (uy == static_cast<std::int32_t>(0x80000000)) {
    if (dy == 0) return (ux & 0x80000000) == 0 ? -0.0 : atan2_mopi;
  }
  if (x == 0) return (uy & 0x80000000) == 0 ? atan2_hpi : atan2_mhpi;
  if (ux == 0x7ff00000) {
    if (dx == 0) {
      if (uy == 0x7ff00000) {
        if (dy == 0) return atan2_qpi;
      } else if (uy == static_cast<std::int32_t>(0xfff00000)) {
        if (dy == 0) return atan2_mqpi;
      } else {
        return (uy & 0x80000000) == 0 ? 0.0 : -0.0;
      }
    }
  } else if (ux == static_cast<std::int32_t>(0xfff00000)) {
    if (dx == 0) {
      if (uy == 0x7ff00000) {
        if (dy == 0) return atan2_tqpi;
      } else if (uy == static_cast<std::int32_t>(0xfff00000)) {
        if (dy == 0) return atan2_mtqpi;
      } else {
        return (uy & 0x80000000) == 0 ? atan2_opi : atan2_mopi;
      }
    }
  }
  if (uy == 0x7ff00000) {
    if (dy == 0) return atan2_hpi;
  } else if (uy == static_cast<std::int32_t>(0xfff00000)) {
    if (dy == 0) return atan2_mhpi;
  }
  double ax = (x < 0) ? -x : x;
  double ay = (y < 0) ? -y : y;
  const int de = (uy & 0x7ff00000) - (ux & 0x7ff00000);
  if (de >= ep) return (y > 0) ? atan2_hpi : atan2_mhpi;
  if (de <= em) {
    if (x > 0) return copysign_(ay / ax, y);
    return (y > 0) ? atan2_opi : atan2_mopi;
  }
  if (ax < atan2_twom500 || ay < atan2_twom500) {
    ax *= atan2_two500;
    ay *= atan2_two500;
  }
  if (ax > atan2_two500 || ay > atan2_two500) {
    ax *= atan2_twom500;
    ay *= atan2_twom500;
  }
  double u, du;
  if (ay < ax) {
    u = ay / ax;
    const double v = ax * u;
    const double vv = fma_(ax, u, -v);
    du = ((ay - v) - vv) / ax;
  } else {
    u = ax / ay;
    const double v = ay * u;
    const double vv = fma_(ay, u, -v);
    du = ((ax - v) - vv) / ay;
  }
  auto poly_hi = [](double v) {  // d3 + v*(d5 + v*(d7 + ...)) as the fused chain GCC makes
    double r = fma_(v, atan2_d13, atan2_d11);
    r = fma_(r, v, atan2_d9);
    r = fma_(r, v, atan2_d7);
    r = fma_(r, v, atan2_d5);
    r = fma_(r, v, atan2_d3);
    return r;
  };
  if (x > 0) {
    if (ay < ax) {
      if (u < atan2_inv16) {
        const double v = u * u;
        const double zz = fma_(u * v, poly_hi(v), du);
        return copysign_(u + zz, y);
      }
      int i = static_cast<int>(fma_(u, 256.0, TWO52) - TWO52);
      i -= 16;
      const double t3 = u - cij(i, 0);
      const double v = du + t3;
      const double dv = (fabs_(t3) > fabs_(du)) ? (t3 - v) + du : (du - v) + t3;
      const double t1 = cij(i, 1), t2 = cij(i, 2);
      const double c3 = fma_(fma_(fma_(cij(i, 6), v, cij(i, 5)), v, cij(i, 4)), v, cij(i, 3));
      const double zz = fma_(v, t2, fma_(dv, t2, (v * v) * c3));
      return copysign_(t1 + zz, y);
    }
    if (u < atan2_inv16) {
      const double v = u * u;
      const double zz = (u * v) * poly_hi(v);
      const double t2 = atan2_hpi - u;
      const double cor = (atan2_hpi - t2) - u;
      const double t3 = ((atan2_hpi1 + cor) - du) - zz;
      return copysign_(t2 + t3, y);
    }
    int i = static_cast<int>(fma_(u, 256.0, TWO52) - TWO52);
    i -= 16;
    const double v = (u - cij(i, 0)) + du;
    double c = fma_(cij(i, 6), v, cij(i, 5));
    c = fma_(c, v, cij(i, 4));
    c = fma_(c, v, cij(i, 3));
    c = fma_(c, v, cij(i, 2));
    const double zz = fma_(-c, v, atan2_hpi1);
    const double t1 = atan2_hpi - cij(i, 1);
    return copysign_(zz + t1, y);
  }
  if (ax < ay) {
    if (u < atan2_inv16) {
      const double v = u * u;
      const double zz = (u * v) * poly_hi(v);
      const double t2 = u + atan2_hpi;
      const double cor = (atan2_hpi - t2) + u;
      const double t3 = ((cor + atan2_hpi1) + du) + zz;
      return copysign_(t2 + t3, y);
    }
    int i = static_cast<int>(fma_(u, 256.0, TWO52) - TWO52);
    i -= 16;
    const double v = (u - cij(i, 0)) + du;
    double c = fma_(cij(i, 6), v, cij(i, 5));
    c = fma_(c, v, cij(i, 4));
    c = fma_(c, v, cij(i, 3));
    c = fma_(c, v, cij(i, 2));
    const double zz = fma_(c, v, atan2_hpi1);
    const double t1 = cij(i, 1) + atan2_hpi;
    return copysign_(zz + t1, y);
  }
  if (u < atan2_inv16) {
    const double v = u * u;
    const double zz = (u * v) * poly_hi(v);
    const double t2 = atan2_opi - u;
    const double cor = (atan2_opi - t2) - u;
    const double t3 = ((cor + atan2_opi1) - du) - zz;
    return copysign_(t2 + t3, y);
  }
  int i = static_cast<int>(fma_(u, 256.0, TWO52) - TWO52);
  i -= 16;
  const double v = (u - cij(i, 0)) + du;
  double c = fma_(cij(i, 6), v, cij(i, 5));
  c = fma_(c, v, cij(i, 4));
  c = fma_(c, v, cij(i, 3));
  c = fma_(c, v, cij(i, 2));
  const double zz = fma_(-c, v, atan2_opi1);
  const double t1 = atan2_opi - cij(i, 1);
  return copysign_(zz + t1, y);
}

namespace detail {

// tan's three pieces shared by every range: the small-argument branch of a reduced (a, da)
LFRIC_GLIBC_FN double tan_core(double a, double da, int n, int mode_split) {
  (void)mode_split;
  double ya, yya;
  int sy;
  if (a < 0.0) {
    ya = -a;
    yya = -da;
    sy = -1;
  } else {
    ya = a;
    yya = da;
    sy = 1;
  }
  if (ya <= tan_gy2) {
    const double a2 = a * a;
    double t2 = fma_(a2, tan_d11, tan_d9);
    t2 = fma_(a2, t2, tan_d7);
    t2 = fma_(a2, t2, tan_d5);
    t2 = fma_(a2, t2, tan_d3);
    t2 = fma_(a * a2, t2, da);
    if (n) {
      const double b = a + t2;
      const double db = (fabs_(a) > fabs_(t2)) ? (a - b) + t2 : (t2 - b) + a;
      const double c0 = 1.0 / b;
      const double u = c0 * b;
      const double uu = fma_(c0, b, -u);
      const double cc = fma_(-db, c0, ((1.0 - u) - uu) + 0.0) / b;
      const double c = c0 + cc;
      const double dc = (c0 - c) + cc;
      return -(c + dc);
    }
    return a + t2;
  }
  const int i = static_cast<int>(fma_(ya, 256.0, tan_mfftnhf));
  const double z0 = ya - xfg(i, 0);
  const double z = yya + z0;
  const double z2 = z * z;
  const double pz = fma_(z * z2, fma_(z2, tan_e1, tan_e0), z);
  const double fi = xfg(i, 1), gi = xfg(i, 2);
  const double fg = pz * (fi + gi);
  if (n) {
    const double t2 = fg / (pz + fi);
    const double y = gi - t2;
    return (-static_cast<double>(sy)) * y;
  }
  const double t2 = fg / (gi - pz);
  const double y = fi + t2;
  return static_cast<double>(sy) * y;
}

}  // namespace detail

// glibc s_tan.c __tan (fma variant)
LFRIC_GLIBC_FN double tan(double x) {
  using namespace detail;
  const std::int32_t ux = static_cast<std::int32_t>(hi32(x));
  if ((ux & 0x7ff00000) == 0x7ff00000) return x - x;
  const double w = (x < 0.0) ? -x : x;
  if (w <= tan_g1) return x;
  if (w <= tan_g2) {
    const double x2 = x * x;
    double t2 = fma_(x2, tan_d11, tan_d9);
    t2 = fma_(x2, t2, tan_d7);
    t2 = fma_(x2, t2, tan_d5);
    t2 = fma_(x2, t2, tan_d3);
    return fma_(x * x2, t2, x);
  }
  if (w <= tan_g3) {
    const int i = static_cast<int>(fma_(w, 256.0, tan_mfftnhf));
    const double z = w - xfg(i, 0);
    const double z2 = z * z;
    const double s = (x < 0.0) ? -1 : 1;
    const double pz = fma_(z * z2, fma_(z2, tan_e1, tan_e0), z);
    const double fi = xfg(i, 1), gi = xfg(i, 2);
    const double t2 = (pz * (fi + gi)) / (gi - pz);
    return s * (fi + t2);
  }
  if (w <= tan_g4) {
    const double t = fma_(x, tan_hpinv, tan_toint);
    const double xn = t - tan_toint;
    const double t1 = fma_(-xn, tan_mp2, fma_(-xn, tan_mp1, x));
    const int n = static_cast<int>(lo32(t) & 1);
    const double a = fma_(-xn, tan_mp3, t1);
    const double da = fma_(-xn, tan_mp3, t1 - a);
    return tan_core(a, da, n, 0);
  }
  if (w <= tan_g5) {
    const double t = fma_(x, tan_hpinv, tan_toint);
    const double xn = t - tan_toint;
    const double t1 = fma_(-xn, tan_mp2, fma_(-xn, tan_mp1, x));
    const int n = static_cast<int>(lo32(t) & 1);
    const double tt = fma_(-xn, tan_pp3, t1);
    const double da0 = fma_(-xn, tan_pp3, t1 - tt);
    const double a0 = fma_(-xn, tan_pp4, tt);
    const double da1 = fma_(-xn, tan_pp4, tt - a0) + da0;
    const double a = a0 + da1;
    const double da = (fabs_(a0) > fabs_(da1)) ? (a0 - a) + da1 : (da1 - a) + a0;
    return tan_core(a, da, n, 1);
  }
  double a0, da0;
  const int n = branred(x, &a0, &da0) & 1;
  const double a = a0 + da0;
  const double da = (fabs_(a0) > fabs_(da0)) ? (a0 - a) + da0 : (da0 - a) + a0;
  return tan_core(a, da, n, 2);
}

namespace detail {

// asin / acos share the table of acos_table; asin returns a[n+K+2] + t (sign applied by the caller)
LFRIC_GLIBC_FN double asin_table(double x, bool pos, int n, int K) {
  const double xx = pos ? x - asncs(n) : -x - asncs(n);
  double acc = asncs(n + K);
  for (int j = K - 1; j >= 2; --j) acc = fma_(acc, xx, asncs(n + j));
  const double p = fma_(xx * xx, acc, asncs(n + K + 1));
  const double t = fma_(asncs(n + 1), xx, p);
  const double res = asncs(n + K + 2) + t;
  return pos ? res : -res;
}

}  // namespace detail

// glibc e_asin.c __ieee754_asin (fma variant); |x| > 1 gives NaN
LFRIC_GLIBC_FN double asin(double x) {
  using namespace detail;
  constexpr double f1 = 1.66666666666664110590506577996662E-01, f2 = 7.50000000026122686814431784722623E-02,
                   f3 = 4.46428561421059750978517350006940E-02, f4 = 3.03821268582119319911193410625235E-02,
                   f5 = 2.23551211026525610742786300334557E-02, f6 = 1.81382903404565056280372531963613E-02;
  constexpr double rt0 = 9.99999999859990725855365213134618E-01, rt1 = 4.99999999495955425917856814202739E-01,
                   rt2 = 3.75017500867345182581453026130850E-01, rt3 = 3.12523626554518656309172508769531E-01;
  constexpr double t24 = 16777216.0;
  const std::int32_t m = static_cast<std::int32_t>(hi32(x));
  const std::uint32_t k = static_cast<std::uint32_t>(m) & 0x7fffffffu;
  const bool pos = m > 0;
  if (k < 0x3e500000) return x;
  if (k < 0x3fc00000) {
    const double x2 = x * x;
    const double P = fma_(fma_(fma_(fma_(fma_(x2, f6, f5), x2, f4), x2, f3), x2, f2), x2, f1);
    return fma_(P, x * x2, x);
  }
  if (k < 0x3fe00000) {
    const int n = k < 0x3fd00000 ? static_cast<int>(11 * ((k & 0x000fffffu) >> 15)) : static_cast<int>(11 * ((k & 0x000fffffu) >> 14) + 352);
    return asin_table(x, pos, n, 6);
  }
  if (k < 0x3fe80000) return asin_table(x, pos, 1056 + static_cast<int>((k & 0x000fe000u) >> 11) * 3, 7);
  if (k < 0x3fed8000) return asin_table(x, pos, 992 + static_cast<int>((k & 0x000fe000u) >> 13) * 13, 8);
  if (k < 0x3fee8000) return asin_table(x, pos, 884 + static_cast<int>((k & 0x000fe000u) >> 13) * 14, 9);
  if (k < 0x3fef0000) return asin_table(x, pos, 768 + static_cast<int>((k & 0x000fe000u) >> 13) * 15, 10);
  if (k < 0x3ff00000) {
    const double z = 0.5 * (pos ? 1.0 - x : 1.0 + x);
    const std::uint32_t kz = hi32(z);
    double t = inroot[(kz & 0x001fffffu) >> 14] * powtwo[511 - (kz >> 21)];
    const double r = fma_(-(t * t), z, 1.0);
    t = fma_(fma_(fma_(r, rt3, rt2), r, rt1), r, rt0) * t;
    const double c = z * t;
    const double th = fma_(-(t * 0.5), c, 1.5);
    const double y = (c + t24) - t24;
    const double cc = fma_(-y, y, z) / fma_(th, c, y);
    const double p = fma_(fma_(fma_(fma_(fma_(z, f6, f5), z, f4), z, f3), z, f2), z, f1) * z;
    const double cor = fma_(-((y + cc) * 2.0), p, fma_(-cc, 2.0, hp1));
    const double res1 = fma_(-y, 2.0, hp0);
    const double res = cor + res1;
    return pos ? res : -res;
  }
  if (k == 0x3ff00000 && lo32(x) == 0) return pos ? hp0 : -hp0;
  return invalid(x);
}

// glibc e_log10.c __ieee754_log10
LFRIC_GLIBC_FN double log10(double x) {
  using namespace detail;
  constexpr double two54 = 1.80143985094819840000e+16, ivln10 = 4.34294481903251816668e-01,
                   log10_2hi = 3.01029995663611771306e-01, log10_2lo = 3.69423907715893078616e-13;
  std::int64_t hx = static_cast<std::int64_t>(asuint64(x));
  std::int32_t k = 0;
  if (hx < 0x0010000000000000ll) {
    if ((static_cast<std::uint64_t>(hx) & 0x7fffffffffffffffull) == 0) return -two54 / fabs_(x);
    if (hx < 0) return invalid(x);
    k -= 54;
    x *= two54;
    hx = static_cast<std::int64_t>(asuint64(x));
  }
  if (hx >= 0x7ff0000000000000ll) return x + x;
  k += static_cast<std::int32_t>((hx >> 52) - 1023);
  const std::int64_t i = static_cast<std::int64_t>((static_cast<std::uint64_t>(static_cast<std::int64_t>(k)) & 0x8000000000000000ull) >> 63);
  hx = (hx & 0x000fffffffffffffll) | ((0x3ff - i) << 52);
  const double y = static_cast<double>(k + static_cast<std::int32_t>(i));
  x = asdouble(static_cast<std::uint64_t>(hx));
  const double z = fma_(y, log10_2lo, ivln10 * glibc_libm::log(x));
  return fma_(y, log10_2hi, z);
}

// ---- single precision (glibc 2.43 sysdeps/ieee754/flt-32/: e_expf.c, e_logf.c, e_powf.c, s_tanf.c) ----
// expf, logf and powf are the `_fma` ifunc variants (the CPU here has FMA and AVX2): the contractions are the ones GCC's
// optimized tree dump shows for the glibc source compiled with `-mfma -mavx2`. tanf (CORE-MATH's, correctly rounded) has
// no variant and is not contracted.
namespace detail {

LFRIC_GLIBC_FN std::uint32_t asuint(float f) {
  std::uint32_t i;
  std::memcpy(&i, &f, sizeof i);
  return i;
}
LFRIC_GLIBC_FN float asfloat(std::uint32_t i) {
  float f;
  std::memcpy(&f, &i, sizeof f);
  return f;
}
// x86's default NaN (sign bit set) for invalid operations; a NaN input comes back quieted.
LFRIC_GLIBC_FN float invalidf(float x) {
  if (x != x) return asfloat(asuint(x) | 0x00400000u);
  return asfloat(0xffc00000u);
}

constexpr double expf_invln2N = 0x1.71547652b82fep+0 * 32;
constexpr double expf_shift = 0x1.8p+52;
constexpr double powf_shift_scaled = 0x1.8p+52 / 32;
constexpr std::uint32_t powf_sign_bias = 1u << (5 + 11);

// glibc e_powf.c log2_inline: log2(x) for the bits ix of a positive normal float
LFRIC_GLIBC_FN double powf_log2_inline(std::uint32_t ix) {
  const std::uint32_t tmp = ix - 0x3f330000u;
  const int i = static_cast<int>((tmp >> (23 - 4)) % 16);
  const std::uint32_t top = tmp & 0xff800000u;
  const std::uint32_t iz = ix - top;
  const int k = static_cast<std::int32_t>(top) >> 23;
  const double invc = powf_log2_tab[2 * i], logc = powf_log2_tab[2 * i + 1];
  const double z = asfloat(iz);
  const double r = fma_(invc, z, -1.0);
  const double y0 = logc + static_cast<double>(k);
  const double r2 = r * r;
  const double y = fma_(powf_log2_poly[0], r, powf_log2_poly[1]);
  const double p = fma_(powf_log2_poly[2], r, powf_log2_poly[3]);
  const double r4 = r2 * r2;
  double q = fma_(powf_log2_poly[4], r, y0);
  q = fma_(p, r2, q);
  return fma_(y, r4, q);
}
// glibc e_powf.c exp2_inline (not fused with the product that forms xd: xd is also tested bitwise)
LFRIC_GLIBC_FN double powf_exp2_inline(double xd, std::uint32_t sign_bias) {
  double kd = xd + powf_shift_scaled;
  const std::uint64_t ki = asuint64(kd);
  kd -= powf_shift_scaled;
  const double r = xd - kd;
  std::uint64_t t = exp2f_tab[ki % 32];
  const std::uint64_t ski = ki + sign_bias;
  t += ski << (52 - 5);
  const double s = asdouble(t);
  const double z = fma_(exp2f_poly[0], r, exp2f_poly[1]);
  const double r2 = r * r;
  double y = fma_(exp2f_poly[2], r, 1.0);
  y = fma_(z, r2, y);
  return y * s;
}
// 0: not an integer, 1: odd integer, 2: even integer (iy: bits of a non-zero finite float)
LFRIC_GLIBC_FN int powf_checkint(std::uint32_t iy) {
  const int e = static_cast<int>(iy >> 23 & 0xff);
  if (e < 0x7f) return 0;
  if (e > 0x7f + 23) return 2;
  if (iy & ((1u << (0x7f + 23 - e)) - 1)) return 0;
  if (iy & (1u << (0x7f + 23 - e))) return 1;
  return 2;
}
LFRIC_GLIBC_FN bool powf_zeroinfnan(std::uint32_t ix) { return 2 * ix - 1 >= 2u * 0x7f800000u - 1; }

struct TanfStar {
  float arg, rh, rl;
};

// glibc s_tanf.c rltl: argument reduction for |z| < 2^28
LFRIC_GLIBC_FN double tanf_rltl(float z, int* q) {
  const double x = z;
  const double idl = -0x1.b1bbead603d8bp-32 * x;
  const double idh = 0x1.45f306ep-1 * x;
  const double id = rint(idh);
  *q = static_cast<int>(static_cast<std::int64_t>(id));
  return (idh - id) + idl;
}
// glibc s_tanf.c rbig: argument reduction for |x| >= 2^28
LFRIC_GLIBC_FN double tanf_rbig(std::uint32_t u, int* q) {
  using u128 = unsigned __int128;
  const std::uint64_t ipi[] = {0xfe5163abdebbc562ull, 0xdb6295993c439041ull, 0xfc2757d1f534ddc0ull, 0xa2f9836e4e441529ull};
  const int e = static_cast<int>((u >> 23) & 0xff);
  const std::uint64_t m = (u & (~0u >> 9)) | 1u << 23;
  const u128 p0 = static_cast<u128>(m) * ipi[0];
  u128 p1 = static_cast<u128>(m) * ipi[1];
  p1 += p0 >> 64;
  u128 p2 = static_cast<u128>(m) * ipi[2];
  p2 += p1 >> 64;
  u128 p3 = static_cast<u128>(m) * ipi[3];
  p3 += p2 >> 64;
  const std::uint64_t p3h = static_cast<std::uint64_t>(p3 >> 64);
  const std::uint64_t p3l = static_cast<std::uint64_t>(p3);
  const std::uint64_t p2l = static_cast<std::uint64_t>(p2);
  const std::uint64_t p1l = static_cast<std::uint64_t>(p1);
  std::int64_t a;
  int i;
  const int k = e - 127, s = k - 23;
  if (s < 64) {
    i = static_cast<int>(p3h << s | p3l >> (64 - s));
    a = static_cast<std::int64_t>(p3l << s | p2l >> (64 - s));
  } else if (s == 64) {
    i = static_cast<int>(p3l);
    a = static_cast<std::int64_t>(p2l);
  } else {
    i = static_cast<int>(p3l << (s - 64) | p2l >> (128 - s));
    a = static_cast<std::int64_t>(p2l << (s - 64) | p1l >> (128 - s));
  }
  int sgn = static_cast<int>(u);
  sgn >>= 31;
  const std::int64_t sm = a >> 63;
  i -= static_cast<int>(sm);
  const double z = static_cast<double>(a ^ sgn) * 0x1p-64;
  i = (i ^ sgn) - sgn;
  *q = i;
  return z;
}

LFRIC_GLIBC_TABLE TanfStar tanf_star[8] = {
    {0x1.143ec4p+0f, 0x1.ddf9f6p+0f, -0x1.891d24p-52f},   {0x1.ada6aap+27f, 0x1.e80304p-3f, 0x1.419f46p-58f},
    {0x1.af61dap+48f, 0x1.60d1c8p-2f, -0x1.2d6c3ap-55f},  {0x1.0088bcp+52f, 0x1.ca1edp+0f, 0x1.f6053p-53f},
    {0x1.f90dfcp+72f, 0x1.597f9cp-1f, 0x1.925978p-53f},   {0x1.cc4e22p+85f, -0x1.f33584p+1f, 0x1.d7254ap-51f},
    {0x1.a6ce12p+86f, -0x1.c5612ep-1f, -0x1.26c33ep-53f}, {0x1.6a0b76p+102f, -0x1.e42a1ep+0f, -0x1.1dc906p-52f},
};

}  // namespace detail

// glibc e_expf.c __expf (fma variant)
LFRIC_GLIBC_FN float expf(float x) {
  using namespace detail;
  const double xd = x;
  const std::uint32_t abstop = (asuint(x) >> 20) & 0x7ff;
  if (abstop >= (asuint(88.0f) >> 20)) {
    if (asuint(x) == asuint(-HUGE_VALF)) return 0.0f;
    if (abstop >= (asuint(HUGE_VALF) >> 20)) return x + x;
    if (x > 0x1.62e42ep6f) return HUGE_VALF;
    if (x < -0x1.9fe368p6f) return 0.0f;
  }
  double kd = fma_(xd, expf_invln2N, expf_shift);
  const std::uint64_t ki = asuint64(kd);
  kd -= expf_shift;
  const double r = fma_(xd, expf_invln2N, -kd);
  std::uint64_t t = exp2f_tab[ki % 32];
  t += ki << (52 - 5);
  const double s = asdouble(t);
  const double z = fma_(exp2f_poly_scaled[0], r, exp2f_poly_scaled[1]);
  const double r2 = r * r;
  double y = fma_(exp2f_poly_scaled[2], r, 1.0);
  y = fma_(z, r2, y);
  y = y * s;
  return static_cast<float>(y);
}

// glibc e_logf.c __logf (fma variant)
LFRIC_GLIBC_FN float logf(float x) {
  using namespace detail;
  std::uint32_t ix = asuint(x);
  if (ix == 0x3f800000u) return 0.0f;
  if (ix - 0x00800000u >= 0x7f800000u - 0x00800000u) {
    if (ix * 2 == 0) return -HUGE_VALF;
    if (ix == 0x7f800000u) return x;
    if ((ix & 0x80000000u) || ix * 2 >= 0xff000000u) return invalidf(x);
    ix = asuint(x * 0x1p23f);
    ix -= 23u << 23;
  }
  const std::uint32_t tmp = ix - 0x3f330000u;
  const int i = static_cast<int>((tmp >> (23 - 4)) % 16);
  const int k = static_cast<std::int32_t>(tmp) >> 23;
  const std::uint32_t iz = ix - (tmp & 0xff800000u);
  const double invc = logf_tab[2 * i], logc = logf_tab[2 * i + 1];
  const double z = asfloat(iz);
  const double r = fma_(invc, z, -1.0);
  const double y0 = fma_(static_cast<double>(k), 0x1.62e42fefa39efp-1, logc);
  const double r2 = r * r;
  double y = fma_(logf_poly[1], r, logf_poly[2]);
  y = fma_(logf_poly[0], r2, y);
  y = fma_(r2, y, r + y0);
  return static_cast<float>(y);
}

// glibc e_powf.c __powf (fma variant)
LFRIC_GLIBC_FN float powf(float x, float y) {
  using namespace detail;
  std::uint32_t sign_bias = 0;
  std::uint32_t ix = asuint(x);
  const std::uint32_t iy = asuint(y);
  if (ix - 0x00800000u >= 0x7f800000u - 0x00800000u || powf_zeroinfnan(iy)) {
    if (powf_zeroinfnan(iy)) {
      if (2 * iy == 0) return (x != x && !(ix & 0x00400000u)) ? x + y : 1.0f;
      if (ix == 0x3f800000u) return (y != y && !(iy & 0x00400000u)) ? x + y : 1.0f;
      if (2 * ix > 2u * 0x7f800000u || 2 * iy > 2u * 0x7f800000u) return x + y;
      if (2 * ix == 2 * 0x3f800000u) return 1.0f;
      if ((2 * ix < 2 * 0x3f800000u) == !(iy & 0x80000000u)) return 0.0f;
      return y * y;
    }
    if (powf_zeroinfnan(ix)) {
      float x2 = x * x;
      if (ix & 0x80000000u && powf_checkint(iy) == 1) {
        x2 = -x2;
        sign_bias = 1;
      }
      return iy & 0x80000000u ? 1 / x2 : x2;
    }
    if (ix & 0x80000000u) {
      const int yint = powf_checkint(iy);
      if (yint == 0) return invalidf(x);
      if (yint == 1) sign_bias = powf_sign_bias;
      ix &= 0x7fffffffu;
    }
    if (ix < 0x00800000u) {
      ix = asuint(x * 0x1p23f);
      ix &= 0x7fffffffu;
      ix -= 23u << 23;
    }
  }
  const double ylogx = static_cast<double>(y) * powf_log2_inline(ix);
  if ((asuint64(ylogx) >> 47 & 0xffff) >= asuint64(126.0) >> 47) {
    if (ylogx <= -150.0) return sign_bias ? -0.0f : 0.0f;
    if (ylogx > 0x1.fffffffd1d571p+6) return sign_bias ? -HUGE_VALF : HUGE_VALF;
    if (ylogx > 0x1.fffffffa3aae2p+6) {
      // |x^y| > 0x1.fffffep127: rounds to the largest float unless ylogx == 0x1.fffffffa3aae3p+6 (1 + 2^-25 == 1 in float)
      return sign_bias ? -0x1.fffffep127f : 0x1.fffffep127f;
    }
  }
  return static_cast<float>(powf_exp2_inline(ylogx, sign_bias));
}

// glibc s_tanf.c __tanf (CORE-MATH)
LFRIC_GLIBC_FN float tanf(float x) {
  using namespace detail;
  const std::uint32_t t = asuint(x);
  const int e = static_cast<int>((t >> 23) & 0xff);
  int i;
  double z;
  if (e < 127 + 28) {
    if (e < 115) {
      if (e < 102) return std::fma(x, std::fabs(x), x);
      const float x2 = x * x;
      return std::fma(x, 0x1.555556p-2f * x2, x);
    }
    z = tanf_rltl(x, &i);
  } else if (e < 0xff) {
    z = tanf_rbig(t, &i);
  } else {
    if (t << 9) return x + x;
    return invalidf(x);
  }
  const double z2 = z * z;
  const double z4 = z2 * z2;
  double n = 0x1.921fb54442d18p+0 + z2 * -0x1.fd226e573289fp-2;
  const double n2 = 0x1.b7a60c8dac9f6p-6 + z2 * -0x1.725beb40f33e5p-13;
  n += z4 * n2;
  double d = 0x1p+0 + z2 * -0x1.2395347fb829dp+0;
  const double d2 = 0x1.2313660f29c36p-3 + z2 * -0x1.9a707ab98d1c1p-9;
  d += z4 * d2;
  n *= z;
  const double s0 = (i & 1) ? 1.0 : 0.0;
  const double s1 = (i & 1) ? 0.0 : 1.0;
  const double r1 = (n * s1 - d * s0) / (n * s0 + d * s1);
  const std::uint64_t tail = (asuint64(r1) + 7) & (~UINT64_C(0) >> 35);
  if (tail <= 14) {
    const std::uint32_t ax = t & (~0u >> 1);
    const std::uint32_t sgn = t >> 31;
    for (int j = 0; j < 8; ++j)
      if (asuint(tanf_star[j].arg) == ax) return sgn ? -tanf_star[j].rh - tanf_star[j].rl : tanf_star[j].rh + tanf_star[j].rl;
  }
  return static_cast<float>(r1);
}


}  // namespace lfric::glibc_libm
