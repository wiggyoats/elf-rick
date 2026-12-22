#pragma once
// Shared by glibc_libm_check.cpp (host) and glibc_libm_device_check.cu (device).
// Checks lfric::glibc_libm against the installed libm, bit for bit, on random and edge inputs.
//   g++ -O2 -mfma -ffp-contract=off -std=c++20 -pthread -I lfric_core/support glibc_libm_check.cpp -o check
//   ./check <function|all> <samples per thread> [threads]
// Build with -ffp-contract=off so only the explicit fma() calls fuse.
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>
#include "glibc_libm.hpp"
#include "glibc_libm_tanh.hpp"
#include "glibc_libm_erf.hpp"

namespace g = lfric::glibc_libm;
static inline std::uint64_t bits(double x) { std::uint64_t u; std::memcpy(&u, &x, 8); return u; }
static inline double fromb(std::uint64_t u) { double x; std::memcpy(&x, &u, 8); return x; }
struct Rng {
  std::uint64_t s;
  std::uint64_t next() { s += 0x9e3779b97f4a7c15ull; std::uint64_t z = s; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; return z ^ (z >> 31); }
  double u01() { return (next() >> 11) * 0x1p-53; }
};
static bool same(double a, double b) { return bits(a) == bits(b) || (std::isnan(a) && std::isnan(b)); }

// input generators: each returns an argument pair (b unused for one-argument functions)
static void gen(const std::string& f, Rng& r, long i, double& a, double& b) {
  b = 0;
  const int m = static_cast<int>(i % 8);
  if (f == "exp") {
    a = m < 3 ? (r.u01() - 0.5) * 1500 : m < 5 ? (r.u01() - 0.5) * 40 : m == 5 ? (r.u01() - 0.5) * 1e-2 : m == 6 ? fromb(r.next()) : (r.u01() - 0.5) * 2;
  } else if (f == "log") {
    a = m < 2 ? std::ldexp(r.u01() + 0.5, static_cast<int>(r.next() % 2100) - 1074) : m < 4 ? 1 + (r.u01() - 0.5) * 0.3 : m == 4 ? r.u01() * 10 : m == 5 ? std::fabs(fromb(r.next())) : m == 6 ? std::ldexp(r.u01(), -1022 - static_cast<int>(r.next() % 52)) : std::exp((r.u01() - 0.5) * 40);
  } else if (f == "pow") {
    a = m < 3 ? r.u01() * 10 : m < 5 ? std::exp((r.u01() - 0.5) * 60) : m == 5 ? std::fabs(fromb(r.next())) : m == 6 ? -r.u01() * 10 : 1 + (r.u01() - 0.5) * 0.01;
    b = (i / 8) % 4 == 0 ? (r.u01() - 0.5) * 2000 : (i / 8) % 4 == 1 ? (r.u01() - 0.5) * 20 : (i / 8) % 4 == 2 ? static_cast<double>(static_cast<long>(r.next() % 41) - 20) : (r.u01() - 0.5) * 3;
    if (m == 7 && (i / 8) % 4 == 3) b = 0.2857142857142857;  // kappa-like exponents
  } else if (f == "sin" || f == "cos") {
    a = m < 3 ? (r.u01() - 0.5) * 8 : m < 5 ? (r.u01() - 0.5) * 200 : m == 5 ? (r.u01() - 0.5) * 1e8 : m == 6 ? (r.u01() - 0.5) * 1e-2 : fromb(r.next());
  } else if (f == "tan") {
    a = m < 3 ? (r.u01() - 0.5) * 3 : m < 5 ? (r.u01() - 0.5) * 100 : m == 5 ? (r.u01() - 0.5) * 1e9 : m == 6 ? (r.u01() - 0.5) * 1e-1 : fromb(r.next());
  } else if (f == "atan") {
    a = m < 3 ? (r.u01() - 0.5) * 4 : m < 5 ? (r.u01() - 0.5) * 200 : m == 5 ? (r.u01() - 0.5) * 1e-1 : m == 6 ? (r.u01() - 0.5) * 1e17 : fromb(r.next());
  } else if (f == "atan2") {
    const double mag = std::exp((r.u01() - 0.5) * (m < 4 ? 8 : m < 6 ? 120 : 1400));
    a = mag * (r.u01() < 0.5 ? -1 : 1) * (r.u01() + 0.1);
    b = (m == 7 ? fromb(r.next()) : std::exp((r.u01() - 0.5) * (m < 4 ? 8 : m < 6 ? 120 : 1400)) * (r.u01() < 0.5 ? -1 : 1));
    if (i % 29 == 0) b = 0.0; if (i % 31 == 0) a = 0.0;
  } else if (f == "asin") {
    a = m < 4 ? (r.u01() - 0.5) * 2 : m < 6 ? (r.u01() < 0.5 ? 1 : -1) * (1 - r.u01() * 1e-3) : m == 6 ? (r.u01() - 0.5) * 1e-2 : fromb(r.next());
  } else if (f == "log10") {
    a = m < 2 ? std::ldexp(r.u01() + 0.5, static_cast<int>(r.next() % 2100) - 1074) : m < 4 ? std::exp((r.u01() - 0.5) * 40) : m == 4 ? r.u01() * 1000 : m == 5 ? std::fabs(fromb(r.next())) : m == 6 ? std::pow(10.0, static_cast<int>(r.next() % 40) - 12) : 1 + (r.u01() - 0.5) * 0.2;
  } else if (f == "tanh" || f == "expm1") {
    a = m < 3 ? (r.u01() - 0.5) * 40 : m == 3 ? (r.u01() - 0.5) * 3 : m == 4 ? (r.u01() - 0.5) * 1600 : m == 5 ? (r.u01() - 0.5) * 1e-2 : m == 6 ? fromb(r.next()) : (r.u01() - 0.5) * 2;
  } else if (f == "erf") {
    a = m < 3 ? (r.u01() - 0.5) * 12 : m == 3 ? (r.u01() - 0.5) * 0.25 : m == 4 ? (r.u01() - 0.5) * 3 : m == 5 ? std::ldexp(r.u01() - 0.5, -static_cast<int>(r.next() % 1074)) : m == 6 ? fromb(r.next()) : (r.u01() - 0.5) * 1e-2;
  } else if (f == "acos") {
    a = m < 4 ? (r.u01() - 0.5) * 2 : m < 6 ? (r.u01() < 0.5 ? 1 : -1) * (1 - r.u01() * 1e-3) : m == 6 ? (r.u01() - 0.5) * 1e-2 : fromb(r.next());
  }
}
static double ref(const std::string& f, double a, double b) {
  if (f == "exp") return std::exp(a);
  if (f == "log") return std::log(a);
  if (f == "pow") return std::pow(a, b);
  if (f == "sin") return std::sin(a);
  if (f == "cos") return std::cos(a);
  if (f == "tan") return std::tan(a);
  if (f == "atan") return std::atan(a);
  if (f == "atan2") return std::atan2(a, b);
  if (f == "asin") return std::asin(a);
  if (f == "log10") return std::log10(a);
  if (f == "tanh") return std::tanh(a);
  if (f == "expm1") return std::expm1(a);
  if (f == "erf") return std::erf(a);
  return std::acos(a);
}

// Boundary neighbourhoods: every double within +-K ulps of the points where glibc switches branch, plus the points themselves.
static std::vector<double> boundaries(const std::string& f) {
  std::vector<double> c;
  auto add = [&](double v) { c.push_back(v); c.push_back(-v); };
  if (f == "exp") for (double v : {0x1p-54, 1.0, 512.0, 1024.0, 709.782712893384, 745.1332191019411, 708.3964185322641, 0.34657359027997264, 1e-300}) add(v);
  if (f == "log") for (double v : {1.0, 1.0 - 0x1p-4, 1.0 + 0x1.09p-4, 0x1p-1022, 0x1p-1074, 1e308, 0x1.6955p-1}) c.push_back(v);
  if (f == "pow") for (double v : {1.0, 0x1p-126, 2.0, 0.5}) c.push_back(v);
  if (f == "sin" || f == "cos") for (double v : {0x1p-26, 0x1p-27, 0.126, 0.855469, 2.426265, 105414350.0, 1e300, 0x1.921fb54442d18p0, 0x1.921fb54442d18p1, 0x1.921fb54442d18p2, 3.141592653589793, 6.283185307179586, 1e22, 0x1p53}) add(v);
  if (f == "acos" || f == "asin") for (double v : {2.77556e-17, 0.125, 0.25, 0.5, 0.75, 0.921875, 0.953125, 0.96875, 1.0, 0x1p-26}) add(v);
  if (f == "tan") for (double v : {1.259e-8, 0.0608, 0.787, 25.0, 1e8, 0.78539816339744828, 1.5707963267948966, 3.141592653589793, 1e22, 0x1p53, 1e300}) add(v);
  if (f == "atan" || f == "atan2") for (double v : {1.290e-8, 0.0625, 1.0, 16.0, 5.805361265115136e15, 0x1p-500, 0x1p500, 1e-300, 1e300}) add(v);
  if (f == "log10") for (double v : {1.0, 10.0, 100.0, 1e22, 0x1p-1022, 0x1p-1074, 0.1, 2.0}) c.push_back(v);
  if (f == "tanh" || f == "expm1") for (double v : {0x1p-54, 0x1p-56, 0x1p-1022, 0.34657359027997264, 0.5, 1.0397207708399179, 1.0, 11.0, 22.0, 0.25, 56 * 0.6931471805599453, 709.782712893384}) add(v);
  if (f == "erf") {
    for (double v : {0x1p-61, 0x1p-1022, 0x1p-1074, 0x1.7afb48dc96626p+2}) add(v);
    for (int k = 1; k <= 95; ++k) add(k / 16.0);  // the intervals of the fast path (every second one also of the accurate path)
#if !defined(__CUDACC__)  // (the exceptional inputs of the accurate path: device tables in a CUDA build, so there only some)
    for (int k = 0; k < g::detail::erf_exc_tiny_len; ++k) add(g::detail::erf_exc_tiny[3 * k]);
    for (int k = 0; k < g::detail::erf_exc_len; ++k) add(g::detail::erf_exc[3 * k]);
#else
    for (double v : {0x1.8430fefa15ceap-61, 0x1.8ca1724e820acp-60, 0x1.e71184977c017p-4, 0x1.ef3067c6cf276p-4, 0x1.bc466342a2296p-1,
                     0x1.589bbd3ae5489p+0, 0x1.f9a4a209ca0e4p+0, 0x1.6c196b0b4ae04p+1, 0x1.fd5d9d8c9ef66p-1}) add(v);
#endif
  }
  return c;
}
static double ulpstep(double v, long n) {
  std::uint64_t u = bits(v);
  return fromb(static_cast<std::uint64_t>(static_cast<std::int64_t>(u) + n));
}
