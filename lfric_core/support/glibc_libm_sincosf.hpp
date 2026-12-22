// glibc's single-precision sinf and acosf for kernel code that must give glibc's results bit for bit on a CUDA device (an addition
// to glibc_libm.hpp, which it includes). device_libm_sincosf.hpp adds lfric::dlibm::sin(float) and acos(float) over them.
//
// Which variant: glibc 2.43 on x86_64 picks sinf by ifunc (`__sinf_fma` with FMA and AVX2, else `__sinf_sse2`). The reference
// machine's CPU has both, so this is `__sinf_fma`: the fused operations below are the ones in the disassembly of the installed
// libm.so.6 (Ubuntu GLIBC 2.43-2ubuntu2.8). acosf has no ifunc variant: the installed code is plain SSE2 mulsd/addsd, so it has
// no fused operation. The tables and coefficients were compared with the bytes of the installed library.
//
// Derived from the GNU C Library 2.43 (https://www.gnu.org/software/libc/), sysdeps/ieee754/flt-32/: s_sinf.c, s_sincosf.h,
// sincosf_poly.h, s_sincosf_data.c (Copyright (C) 2018-2026 Free Software Foundation, Inc., LGPL 2.1 or later; see glibc_libm.hpp),
// and e_acosf.c, s_asincosf_data.c, which come from the CORE-MATH project (file src/binary32/acos/acosf.c):
//   Copyright (c) 2023-2024 Alexei Sibidanov.
//   Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation
//   files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy,
//   modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the
//   Software is furnished to do so, subject to the following conditions: The above copyright notice and this permission notice
//   shall be included in all copies or substantial portions of the Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY
//   OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
//   PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
//   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR
//   THE USE OR OTHER DEALINGS IN THE SOFTWARE.
// Changes: values only (errno and floating-point exception side effects removed); fused operations written as explicit fma().
#pragma once

#include "glibc_libm.hpp"

namespace lfric::glibc_libm {
namespace detail {

// __sincosf_table: the quadrant signs, and the cosine (c0..c4) and sine (s1..s3) polynomials. The second entry has the cosine
// polynomial negated.
struct SincosfTable {
  double sign[4];
  double c0, c1, c2, c3, c4;
  double s1, s2, s3;
};
LFRIC_GLIBC_TABLE SincosfTable sincosf_table[2] = {
    {{1.0, -1.0, -1.0, 1.0},
     0x1p0, -0x1.ffffffd0c621cp-2, 0x1.55553e1068f19p-5, -0x1.6c087e89a359dp-10, 0x1.99343027bf8c3p-16,
     -0x1.555545995a603p-3, 0x1.1107605230bc4p-7, -0x1.994eb3774cf24p-13},
    {{1.0, -1.0, -1.0, 1.0},
     -0x1p0, 0x1.ffffffd0c621cp-2, -0x1.55553e1068f19p-5, 0x1.6c087e89a359dp-10, -0x1.99343027bf8c3p-16,
     -0x1.555545995a603p-3, 0x1.1107605230bc4p-7, -0x1.994eb3774cf24p-13},
};
constexpr double sincosf_hpi_inv = 0x1.45F306DC9C883p+23;  // 2 / pi * 2^24
constexpr double sincosf_hpi = 0x1.921FB54442D18p0;        // pi / 2
constexpr double sincosf_pi63 = 0x1.921FB54442D18p-62;     // 2 pi * 2^-64

// __inv_pio4: 4 / pi to 192 bits, 8 new bits per entry
LFRIC_GLIBC_TABLE std::uint32_t inv_pio4[24] = {
    0xa2u,       0xa2f9u,     0xa2f983u,   0xa2f9836eu, 0xf9836e4eu, 0x836e4e44u, 0x6e4e4415u, 0x4e441529u,
    0x441529fcu, 0x1529fc27u, 0x29fc2757u, 0xfc2757d1u, 0x2757d1f5u, 0x57d1f534u, 0xd1f534ddu, 0xf534ddc0u,
    0x34ddc0dbu, 0xddc0db62u, 0xc0db6295u, 0xdb629599u, 0x6295993cu, 0x95993c43u, 0x993c4390u, 0x3c439041u,
};

LFRIC_GLIBC_FN std::uint32_t abstop12f(float x) { return (asuint(x) >> 20) & 0x7ff; }

// sincosf_poly.h sinf_poly: the sine polynomial for an even quadrant n, the cosine polynomial for an odd one
LFRIC_GLIBC_FN float sinf_poly(double x, double x2, const SincosfTable& p, int n) {
  if ((n & 1) == 0) {
    const double x3 = x * x2;
    const double s1 = fma_(x2, p.s3, p.s2);
    const double x7 = x3 * x2;
    const double s = fma_(x3, p.s1, x);
    return static_cast<float>(fma_(x7, s1, s));
  }
  const double x4 = x2 * x2;
  const double c2 = fma_(x2, p.c4, p.c3);
  const double c1 = fma_(x2, p.c1, p.c0);
  const double x6 = x4 * x2;
  const double c = fma_(x4, p.c2, c1);
  return static_cast<float>(fma_(x6, c2, c));
}

// s_sincosf.h reduce_large: |x| >= 120, by integer arithmetic (xi: the bits of x)
LFRIC_GLIBC_FN double sincosf_reduce_large(std::uint32_t xi, int* np) {
  const int a = static_cast<int>((xi >> 26) & 15);
  const int shift = static_cast<int>((xi >> 23) & 7);
  xi = (xi & 0xffffffu) | 0x800000u;
  xi <<= shift;
  std::uint64_t res0 = static_cast<std::uint32_t>(xi * inv_pio4[a]);  // (a 32-bit product, as in glibc)
  const std::uint64_t res1 = static_cast<std::uint64_t>(xi) * inv_pio4[a + 4];
  const std::uint64_t res2 = static_cast<std::uint64_t>(xi) * inv_pio4[a + 8];
  res0 = (res2 >> 32) | (res0 << 32);
  res0 += res1;
  const std::uint64_t n = (res0 + (1ull << 61)) >> 62;
  res0 -= n << 62;
  const double x = static_cast<double>(static_cast<std::int64_t>(res0));
  *np = static_cast<int>(n);
  return x * sincosf_pi63;
}

LFRIC_GLIBC_TABLE double acosf_b[16] = {
    0x1.fffffffd9ccb8p-1, 0x1.5555c94838007p-3,  0x1.32ded4b7c20fap-4, 0x1.8566df703309ep-5,
    -0x1.980c959bec9a3p-6, 0x1.56fbb04998344p-1, -0x1.403d8e4c49f52p+2, 0x1.b06c3e9f311eap+4,
    -0x1.9ea97c4e2c21fp+6, 0x1.200b8261cc61bp+8, -0x1.2274c2799a5c7p+9, 0x1.a558a59cc19d3p+9,
    -0x1.aca4b6a529ffp+9,  0x1.228744703f813p+9, -0x1.d7dbb0b322228p+7, 0x1.5c2018c0c0105p+5,
};
LFRIC_GLIBC_TABLE double acosf_c0[12] = {
    0x1.555555555529cp-3, 0x1.333333337e0ddp-4, 0x1.6db6db3b4465ep-5, 0x1.f1c72e13ac306p-6,
    0x1.6e89cebe06bc4p-6, 0x1.1c6dcf5289094p-6, 0x1.c6dbbcc7c6315p-7, 0x1.8f8dc2615e996p-7,
    0x1.a5833b7bf15e8p-8, 0x1.43f44ace1665cp-6, -0x1.0fb17df881c73p-6, 0x1.07520c026b2d6p-5,
};
LFRIC_GLIBC_TABLE double acosf_c1[12] = {
    0x1.6a09e667f3bcbp+0,  0x1.e2b7dddff2db9p-4,  0x1.b27247ab42dbcp-6,  0x1.02995cc4e0744p-7,
    0x1.5ffb0276ec8eap-9,  0x1.033885a928decp-10, 0x1.911f2be23f8c7p-12, 0x1.4c3c55d2437fdp-13,
    0x1.af477e1d7b461p-15, 0x1.abd6bdff67dcbp-15, -0x1.1717e86d0fa28p-16, 0x1.6ff526de46023p-16,
};

// e_acosf.c poly12 (no fused operation)
LFRIC_GLIBC_FN double acosf_poly12(double z, const double* c) {
  const double z2 = z * z, z4 = z2 * z2;
  double c0 = c[0] + z * c[1];
  const double c2 = c[2] + z * c[3];
  double c4 = c[4] + z * c[5];
  const double c6 = c[6] + z * c[7];
  double c8 = c[8] + z * c[9];
  const double c10 = c[10] + z * c[11];
  c0 += c2 * z2;
  c4 += c6 * z2;
  c8 += z2 * c10;
  c0 += z4 * (c4 + z4 * c8);
  return c0;
}

}  // namespace detail

// glibc s_sinf.c __sinf (fma variant)
LFRIC_GLIBC_FN float sinf(float y) {
  using namespace detail;
  double x = y;
  int n;
  const std::uint32_t top = abstop12f(y);
  if (top < 0x3f4u) {  // abstop12 (pi / 4)
    if (top < 0x398u) return y;  // abstop12 (0x1p-12f)
    return sinf_poly(x, x * x, sincosf_table[0], 0);
  }
  double s;
  int neg;
  if (top < 0x42fu) {  // abstop12 (120.0f): reduce_fast
    const double r = x * sincosf_hpi_inv;
    n = (static_cast<std::int32_t>(r) + 0x800000) >> 24;
    x = fma_(-static_cast<double>(n), sincosf_hpi, x);
    s = sincosf_table[0].sign[n & 3];
    neg = n & 2;
  } else if (top < 0x7f8u) {
    const std::uint32_t xi = asuint(y);
    const int sign = static_cast<int>(xi >> 31);
    x = sincosf_reduce_large(xi, &n);
    s = sincosf_table[0].sign[(n + sign) & 3];
    neg = (n + sign) & 2;
  } else {
    return invalidf(y);
  }
  return sinf_poly(x * s, x * x, sincosf_table[neg ? 1 : 0], n);
}

// glibc e_acosf.c __acosf (CORE-MATH, correctly rounded; one variant, no fused operation)
LFRIC_GLIBC_FN float acosf(float x) {
  using namespace detail;
  const double pi2 = 0x1.921fb54442d18p+0;
  const double xs = x;
  const std::uint32_t t = asuint(x);
  const std::uint32_t ax = t << 1;
  if (ax >= 0x7f000000u) {                    // |x| >= 1 or NaN: as_special
    if (t == 0x3f800000u) return 0.0f;        // x = 1
    if (t == 0xbf800000u) return 0x1.921fb6p+1f + -0x1p-24f;  // x = -1
    return invalidf(ax > 0xff000000u ? x : 0.0f);
  }
  if (ax < 0x7ec2a1dcu) {  // |x| < 0x1.c2a1dcp-1
    if (ax <= 0x40000000u) return static_cast<float>(pi2);  // |x| < 2^-63
    const double* b = acosf_b;
    const double z = xs;
    const double z2 = z * z;
    const double z4 = z2 * z2;
    const double z8 = z4 * z4;
    const double z16 = z8 * z8;
    const double r = z * ((((b[0] + z2 * b[1]) + z4 * (b[2] + z2 * b[3])) +
                           z8 * ((b[4] + z2 * b[5]) + z4 * (b[6] + z2 * b[7]))) +
                          z16 * (((b[8] + z2 * b[9]) + z4 * (b[10] + z2 * b[11])) +
                                 z8 * ((b[12] + z2 * b[13]) + z4 * (b[14] + z2 * b[15]))));
    const float ub = static_cast<float>(0x1.921fb54574191p+0 - r);
    const float lb = static_cast<float>(0x1.921fb543118ap+0 - r);
    if (ub == lb) return ub;
  }
  // accurate path
  if (ax < (0x7eu << 24)) {
    if (t == 0x328885a3u) return 0x1.921fb6p+0f + 0x1p-25f;
    if (t == 0x39826222u) return 0x1.920f6ap+0f + 0x1p-25f;
    const double x2 = xs * xs;
    return static_cast<float>((pi2 - xs) - (xs * x2) * acosf_poly12(x2, acosf_c0));
  }
  const double bx = std::fabs(xs);
  const double z = 1.0 - bx;
  const double s = std::copysign(std::sqrt(z), xs);
  const double o = (t >> 31) ? 0x1.921fb54442d18p+1 : 0.0;
  return static_cast<float>(o + s * acosf_poly12(z, acosf_c1));
}

}  // namespace lfric::glibc_libm
