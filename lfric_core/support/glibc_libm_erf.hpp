// glibc's double-precision erf for kernel code that must give glibc's results on a CUDA device (an addition to
// glibc_libm.hpp, which it includes): lfric::glibc_libm::erf, a transcription of glibc 2.43's s_erf.c and s_erf_common.c.
// device_libm_erf.hpp adds lfric::dlibm::erf over it.
//
// Which variant the installed libm runs (read from its disassembly, Ubuntu GLIBC 2.43-2ubuntu2): erf is one plain function,
// not an ifunc, built for baseline x86-64. So the compiler contracted nothing: every product and sum of the C source is a
// separate mulsd / addsd in the source's order, and every fma() of the source is a call of libm's fma, a true fused
// multiply-add on this machine. The code below therefore follows the C source as written, with fma_() exactly where it has
// fma(), and must be compiled without contraction (nvcc --fmad=false; host -ffp-contract=off), as glibc_libm.hpp.
//
// Not compared with the installed libm yet: lfric_apps tests/libm has the checks (function "erf").
//
// The source files (glibc took them from the CORE-MATH project) carry this notice:
//   Copyright (c) 2023-2025 Paul Zimmermann
//   Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
//   documentation files (the "Software"), to deal in the Software without restriction, including without limitation the
//   rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit
//   persons to whom the Software is furnished to do so, subject to the following conditions:
//   The above copyright notice and this permission notice shall be included in all copies or substantial portions of the
//   Software.
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE
//   WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
//   COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
//   OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#pragma once

#include "glibc_libm.hpp"

#include "glibc_libm_erf_tables.hpp"

namespace lfric::glibc_libm {

namespace detail {

// s_erf_common.h
LFRIC_GLIBC_FN void erf_fast_two_sum(double* hi, double* lo, double a, double b) {
  *hi = a + b;
  const double e = *hi - a;
  *lo = b - e;
}
LFRIC_GLIBC_FN void erf_two_sum(double* hi, double* lo, double a, double b) {
  *hi = a + b;
  const double aa = *hi - b;
  const double bb = *hi - aa;
  const double da = a - aa;
  const double db = b - bb;
  *lo = da + db;
}
LFRIC_GLIBC_FN void erf_a_mul(double* hi, double* lo, double a, double b) {
  *hi = a * b;
  *lo = fma_(a, b, -*hi);
}

// s_erf_common.c __cr_erf_fast: h + l approximates erf(z) for 0 <= z <= 0x1.7afb48dc96626p+2; returns the relative error
LFRIC_GLIBC_FN double erf_fast(double* h, double* l, double z) {
  double th, tl;
  if (z < 0.0625) {
    double z2h, z2l;
    erf_a_mul(&z2h, &z2l, z, z);
    const double z4 = z2h * z2h;
    const double c9 = fma_(erf_c0[7], z2h, erf_c0[6]);
    double c5 = fma_(erf_c0[5], z2h, erf_c0[4]);
    c5 = fma_(c9, z4, c5);
    erf_a_mul(&th, &tl, z2h, c5);
    erf_fast_two_sum(h, l, erf_c0[2], th);
    *l += tl + erf_c0[3];
    const double h_copy = *h;
    erf_a_mul(&th, &tl, z2h, *h);
    tl += fma_(z2h, *l, erf_c0[1]);
    erf_fast_two_sum(h, l, erf_c0[0], th);
    *l += fma_(z2l, h_copy, tl);
    erf_a_mul(h, &tl, *h, z);
    *l = fma_(*l, z, tl);
    return 0x1.78p-69;
  }
  const std::uint32_t i = static_cast<std::uint32_t>(16.0 * z);
  const double v = static_cast<double>(i);  // floor(16 z): 16 z is positive and below 96
  z = (z - 0.03125) - 0.0625 * v;
  const double* c = &erf_c[(i - 1) * 13];
  const double z2 = z * z, z4 = z2 * z2;
  const double c9 = fma_(c[12], z, c[11]);
  double c7 = fma_(c[10], z, c[9]);
  const double c5 = fma_(c[8], z, c[7]);
  double c3h, c3l;
  erf_fast_two_sum(&c3h, &c3l, c[5], z * c[6]);
  c7 = fma_(c9, z2, c7);
  erf_fast_two_sum(&c3h, &tl, c3h, c5 * z2);
  c3l += tl;
  erf_fast_two_sum(&c3h, &tl, c3h, c7 * z4);
  c3l += tl;
  double c2h, c2l;
  erf_a_mul(&th, &tl, z, c3h);
  erf_fast_two_sum(&c2h, &c2l, c[4], th);
  c2l += fma_(z, c3l, tl);
  erf_a_mul(&th, &tl, z, c2h);
  erf_fast_two_sum(h, l, c[2], th);
  *l += tl + fma_(z, c2l, c[3]);
  erf_a_mul(&th, &tl, z, *h);
  tl = fma_(z, *l, tl);
  erf_fast_two_sum(h, l, c[0], th);
  *l += tl + c[1];
  return 0x1.11p-69;
}

// s_erf_common.c __cr_erf_accurate_tiny, called with exceptions = true (2^-61 <= z < 1/8)
LFRIC_GLIBC_FN void erf_accurate_tiny(double* h, double* l, double z) {
  int i = 0, j = erf_exc_tiny_len;
  while (i + 1 < j) {
    const int k = (i + j) / 2;
    if (erf_exc_tiny[3 * k] <= z) i = k;
    else j = k;
  }
  if (z == erf_exc_tiny[3 * i]) {
    *h = erf_exc_tiny[3 * i + 1];
    *l = erf_exc_tiny[3 * i + 2];
    return;
  }
  const double z2 = z * z;
  double th, tl;
  *h = erf_p[21 / 2 + 4];
  for (int a = 19; a > 11; a -= 2) *h = fma_(*h, z2, erf_p[a / 2 + 4]);
  *l = 0;
  for (int a = 11; a > 7; a -= 2) {
    erf_a_mul(&th, &tl, *h, z);
    tl = fma_(*l, z, tl);
    erf_a_mul(h, l, th, z);
    *l = fma_(tl, z, *l);
    erf_fast_two_sum(h, &tl, erf_p[a / 2 + 4], *h);
    *l += tl;
  }
  for (int a = 7; a >= 1; a -= 2) {
    erf_a_mul(&th, &tl, *h, z);
    tl = fma_(*l, z, tl);
    erf_a_mul(h, l, th, z);
    *l = fma_(tl, z, *l);
    erf_fast_two_sum(h, &tl, erf_p[a - 1], *h);
    *l += erf_p[a] + tl;
  }
  erf_a_mul(h, &tl, *h, z);
  *l = fma_(*l, z, tl);
}

// s_erf.c cr_erf_accurate
LFRIC_GLIBC_FN void erf_accurate(double* h, double* l, double z) {
  for (int i = 0; i < erf_exc_len; i++)
    if (z == erf_exc[3 * i]) {
      *h = erf_exc[3 * i + 1];
      *l = erf_exc[3 * i + 2];
      return;
    }
  if (z < 0.125) {
    erf_accurate_tiny(h, l, z);
    return;
  }
  double th, tl;
  const std::uint32_t i = static_cast<std::uint32_t>(8.0 * z);
  const double v = static_cast<double>(i);  // floor(8 z)
  z = (z - 0.0625) - 0.125 * v;
  const double* p = &erf_c2[(i - 1) * 27];
  *h = p[26];
  for (int j = 17; j > 10; j--) *h = fma_(*h, z, p[8 + j]);
  *l = 0;
  for (int j = 10; j > 7; j--) {
    erf_a_mul(&th, &tl, *h, z);
    tl = fma_(*l, z, tl);
    erf_two_sum(h, l, p[8 + j], th);
    *l += tl;
  }
  for (int j = 7; j >= 0; j--) {
    erf_a_mul(&th, &tl, *h, z);
    tl = fma_(*l, z, tl);
    erf_two_sum(h, l, p[2 * j], th);
    *l += p[2 * j + 1] + tl;
  }
}

}  // namespace detail

// s_erf.c __erf (the inexact and underflow exceptions are not reproduced, only the values)
LFRIC_GLIBC_FN double erf(double x) {
  using namespace detail;
  const double z = fabs_(x);
  const std::uint64_t ux = asuint64(z);
  if (ux > 0x4017afb48dc96626ull) {
    const double os = copysign_(1.0, x);
    const std::uint64_t inf = 0x7ff0000000000000ull;
    if (ux > inf) return x + x;
    if (ux == inf) return os;
    return os - 0x1p-54 * os;
  }
  double h, l;
  if (z < 0x1p-61) {
    if (x == 0) return x;
    const double CH = 0x1.20dd750429b6dp+0, CL = 0x1.1ae3a914fed8p-56;
    const double y = CH * x;
    const double sx = x * 0x1p106;
    erf_a_mul(&h, &l, CH, sx);
    l = fma_(CL, sx, l);
    l += h - y * 0x1p106;
    return fma_(l, 0x1p-106, y);
  }
  const double err = erf_fast(&h, &l, z);
  const std::uint64_t sign = asuint64(x) & 0x8000000000000000ull;
  const double uf = asdouble(asuint64(h) ^ sign);
  const double vf = asdouble(asuint64(l) ^ sign);
  const double left = uf + fma_(err, -uf, vf);
  const double right = uf + fma_(err, uf, vf);
  if (left == right) return left;
  erf_accurate(&h, &l, z);
  return (x >= 0) ? h + l : (-h) + (-l);
}

}  // namespace lfric::glibc_libm
