// MATMUL(a, b) of two rank-2 arrays, summed the way gfortran's run-time
// library sums it.
//
// For two matrices the library uses a blocked routine whose loops the
// compiler unrolled and vectorised when the library was built, so the order
// of additions (and where a multiply and add are fused) depends on where the
// element sits in the result. The rule below was measured on the machine the
// reference ran on (gfortran 15.2 library, AMD CPU: the library's 128-bit AVX
// and FMA variant) for the two shapes LFRic's transport coefficients need,
// (6 x 9)(9 x 6) and (7 x 7)(7 x 9), with 200 random cases each. It is not
// taken from the library's source and is not claimed for other shapes. See
// JOURNAL.md, Finding 10.
//
// For element (i, j) of an (m x k)(k x n) product, with p_l = a(i,l) b(l,j):
//   rows and columns inside the largest multiple of 4:  even and odd l are
//     summed in two lanes with fused multiply-adds, the lanes added, a last
//     odd term fused;
//   a leftover row or column: four lanes of fused multiply-adds, combined
//     (0+2)+(1+3), then the remaining terms in order, fused for a leftover
//     row and unfused for a leftover column;
//   leftover row and column: for k >= 8, products are added in pairs
//     (p0+p2), (p1+p3) into two lanes four terms at a time, unfused, the
//     lanes added and remaining terms fused; for k < 8, in order, fused.
#pragma once

#include <cmath>
#include <stdexcept>
#include <vector>

namespace lfric::gfortran {

using Matrix = std::vector<std::vector<double>>;  // [row][column]

inline double matmul_element(const int k, const int region, const Matrix& a, const Matrix& b, const int i,
                             const int j) {
  const auto x = [&](const int l) { return a[i][l]; };
  const auto y = [&](const int l) { return b[l][j]; };
  if (region == 0) {  // block interior
    double lane[2] = {0.0, 0.0};
    const int paired = k - k % 2;
    for (int l = 0; l < paired; ++l) lane[l % 2] = std::fma(x(l), y(l), lane[l % 2]);
    double s = lane[0] + lane[1];
    for (int l = paired; l < k; ++l) s = std::fma(x(l), y(l), s);
    return s;
  }
  if (region == 1 || region == 2) {  // leftover row (1) or leftover column (2)
    double lane[4] = {0.0, 0.0, 0.0, 0.0};
    const int in_lanes = k - k % 4;
    for (int l = 0; l < in_lanes; ++l) lane[l % 4] = std::fma(x(l), y(l), lane[l % 4]);
    double s = (lane[0] + lane[2]) + (lane[1] + lane[3]);
    for (int l = in_lanes; l < k; ++l) s = region == 1 ? std::fma(x(l), y(l), s) : s + x(l) * y(l);
    return s;
  }
  // leftover row and column
  if (k < 8) {
    double s = 0.0;
    for (int l = 0; l < k; ++l) s = std::fma(x(l), y(l), s);
    return s;
  }
  double lane[2] = {0.0, 0.0};
  const int grouped = k - k % 4;
  for (int g = 0; g < grouped; g += 4)
    for (int q = 0; q < 2; ++q) {
      const double pair = x(g + q) * y(g + q) + x(g + q + 2) * y(g + q + 2);
      lane[q] = lane[q] + pair;
    }
  double s = lane[0] + lane[1];
  for (int l = grouped; l < k; ++l) s = std::fma(x(l), y(l), s);
  return s;
}

// c = MATMUL(a, b) for a (m x k) and b (k x n).
inline Matrix matmul(const Matrix& a, const Matrix& b) {
  const int m = static_cast<int>(a.size()), k = static_cast<int>(b.size()), n = static_cast<int>(b[0].size());
  if (!((m == 6 && k == 9 && n == 6) || (m == 7 && k == 7 && n == 9)))
    throw std::runtime_error("gfortran::matmul: summation order has not been measured for this shape");
  const int block_rows = m - m % 4, block_cols = n - n % 4;
  Matrix c(m, std::vector<double>(n, 0.0));
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < n; ++j) {
      const int region = (i < block_rows ? 0 : 1) + (j < block_cols ? 0 : 2);
      c[i][j] = matmul_element(k, region, a, b, i, j);
    }
  return c;
}

}  // namespace lfric::gfortran
