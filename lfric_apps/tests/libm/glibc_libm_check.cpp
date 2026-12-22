// Checks lfric::glibc_libm (host build) against the installed libm, bit for bit, on random, boundary and swept inputs.
//   g++ -O2 -mfma -ffp-contract=off -std=c++20 -pthread -DHAVE_TRIG -DHAVE_ACOS -I lfric_core/support glibc_libm_check.cpp -o check
//   ./check <exp|log|pow|sin|cos|acos|tanh|expm1|erf|all> <samples per thread> [threads] [sweep]
// Build with -ffp-contract=off so only the explicit fma() calls fuse.
#include "glibc_libm_check_common.hpp"
static double mine(const std::string& f, double a, double b) {
  if (f == "exp") return g::exp(a);
  if (f == "log") return g::log(a);
  if (f == "pow") return g::pow(a, b);
#ifdef HAVE_TRIG
  if (f == "sin") return g::sin(a);
  if (f == "cos") return g::cos(a);
#endif
#ifdef HAVE_ACOS
  if (f == "acos") return g::acos(a);
  if (f == "asin") return g::asin(a);
  if (f == "tan") return g::tan(a);
  if (f == "atan") return g::atan(a);
  if (f == "atan2") return g::atan2(a, b);
  if (f == "log10") return g::log10(a);
  if (f == "tanh") return g::tanh(a);
  if (f == "expm1") return g::expm1(a);
  if (f == "erf") return g::erf(a);
#endif
  return 0;
}
static int check_boundaries(const std::string& f, long K) {
  long bad = 0, tot = 0;
  for (double v : boundaries(f))
    for (long d = -K; d <= K; ++d) {
      const double a = ulpstep(v, d);
      const double bs[] = {0.3, 2.0, -3.0, 0.2857142857142857, 100.5};
      for (double b : (f == "pow") ? std::vector<double>(bs, bs + 5) : std::vector<double>{0.0}) {
        ++tot;
        const double x = ref(f, a, b), y = mine(f, a, b);
        if (!same(x, y) && bad++ < 5) std::printf("MISMATCH %s(%a, %a): libm %a mine %a\n", f.c_str(), a, b, x, y);
      }
    }
  std::printf("%s boundary neighbourhoods: %ld inputs, %ld mismatches\n", f.c_str(), tot, bad);
  return bad != 0;
}
// every top-32-bit pattern (sign, exponent, 20 mantissa bits), random low 32 bits: all exponents and binades covered
static int check_sweep(const std::string& f, int nt) {
  std::atomic<long> bad{0};
  std::vector<std::thread> th;
  for (int t = 0; t < nt; ++t)
    th.emplace_back([&, t] {
      Rng r{777ull + t};
      for (std::uint64_t hi = t; hi < (1ull << 32); hi += nt) {
        const double a = fromb(hi << 32 | (r.next() & 0xffffffffull));
        const double x = ref(f, a, 0.3), y = mine(f, a, 0.3);
        if (!same(x, y) && bad++ < 5) std::printf("MISMATCH %s(%a): libm %a mine %a\n", f.c_str(), a, x, y);
      }
    });
  for (auto& t : th) t.join();
  std::printf("%s sweep of 2^32 top-bit patterns: %ld mismatches\n", f.c_str(), bad.load());
  return bad != 0;
}
int main(int argc, char** argv) {
  std::string which = argc > 1 ? argv[1] : "all";
  const long n = argc > 2 ? std::atol(argv[2]) : 1000000;
  const int nt = argc > 3 ? std::atoi(argv[3]) : 4;
  std::vector<std::string> fs;
  if (which == "all") fs = {"exp", "log", "pow", "sin", "cos", "acos", "asin", "tan", "atan", "atan2", "log10", "tanh", "expm1", "erf"};
  else fs = {which};
  int rc = 0;
  const bool sweep = argc > 4 && std::string(argv[4]) == "sweep";
  for (auto& f : fs) {
    rc |= check_boundaries(f, 20000);
    if (sweep && f != "pow" && f != "atan2") rc |= check_sweep(f, nt);
    std::atomic<long> bad{0};
    std::vector<std::thread> th;
    for (int t = 0; t < nt; ++t)
      th.emplace_back([&, t] {
        Rng r{0x1234567ull * (t + 1) + 99};
        for (long i = 0; i < n; ++i) {
          double a, b;
          gen(f, r, i, a, b);
          const double x = ref(f, a, b), y = mine(f, a, b);
          if (!same(x, y) && bad++ < 5) std::printf("MISMATCH %s(%a, %a): libm %a mine %a\n", f.c_str(), a, b, x, y);
        }
      });
    for (auto& t : th) t.join();
    std::printf("%s: %ld samples, %ld mismatches\n", f.c_str(), n * nt, bad.load());
    if (bad) rc = 1;
  }
  return rc;
}
