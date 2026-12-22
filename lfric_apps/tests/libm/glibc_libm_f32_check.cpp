// Checks the single-precision routines of lfric::glibc_libm (expf, logf, powf, tanf, sinf, acosf) against the installed libm, bit for bit.
//   g++ -O2 -mfma -ffp-contract=off -std=c++20 -pthread -I lfric_core/support glibc_libm_f32_check.cpp -o fcheck
//   ./fcheck <expf|logf|tanf|sinf|acosf|powf|all> [threads] [powf random pairs in millions]
// expf, logf, tanf, sinf and acosf: every one of the 2^32 float bit patterns. powf: random pairs, edge neighbourhoods, and every x
// for a set of fixed exponents. NaNs compare equal to NaNs (any payload).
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
#include "glibc_libm_sincosf.hpp"

namespace g = lfric::glibc_libm;
static inline std::uint32_t bitsf(float x) { std::uint32_t u; std::memcpy(&u, &x, 4); return u; }
static inline float fromf(std::uint32_t u) { float x; std::memcpy(&x, &u, 4); return x; }
static bool samef(float a, float b) { return bitsf(a) == bitsf(b) || (std::isnan(a) && std::isnan(b)); }
struct Rng {
  std::uint64_t s;
  std::uint64_t next() { s += 0x9e3779b97f4a7c15ull; std::uint64_t z = s; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; return z ^ (z >> 31); }
  double u01() { return (next() >> 11) * 0x1p-53; }
};

static int sweep1(const std::string& f, int nt) {
  std::atomic<long> bad{0};
  std::vector<std::thread> th;
  for (int t = 0; t < nt; ++t)
    th.emplace_back([&, t] {
      for (std::uint64_t u = t; u < (1ull << 32); u += nt) {
        const float a = fromf(static_cast<std::uint32_t>(u));
        float x, y;
        if (f == "expf") { x = std::exp(a); y = g::expf(a); }
        else if (f == "logf") { x = std::log(a); y = g::logf(a); }
        else if (f == "sinf") { x = std::sin(a); y = g::sinf(a); }
        else if (f == "acosf") { x = std::acos(a); y = g::acosf(a); }
        else { x = std::tan(a); y = g::tanf(a); }
        if (!samef(x, y) && bad++ < 5) std::printf("MISMATCH %s(%a): libm %a mine %a\n", f.c_str(), a, x, y);
      }
    });
  for (auto& t : th) t.join();
  std::printf("%s: all 2^32 inputs, %ld mismatches\n", f.c_str(), bad.load());
  return bad != 0;
}

static float gen_x(Rng& r, int m) {
  switch (m) {
    case 0: return static_cast<float>(r.u01() * 10);
    case 1: return static_cast<float>(std::exp((r.u01() - 0.5) * 80));
    case 2: return fromf(static_cast<std::uint32_t>(r.next()) & 0x7fffffffu);
    case 3: return static_cast<float>(-r.u01() * 10);
    case 4: return fromf(static_cast<std::uint32_t>(r.next()));
    case 5: return static_cast<float>(1 + (r.u01() - 0.5) * 0.02);
    case 6: return fromf(static_cast<std::uint32_t>(r.next() % 0x00800000u));  // subnormal
    default: return static_cast<float>(std::ldexp(r.u01() + 0.5, static_cast<int>(r.next() % 260) - 130));
  }
}
static float gen_y(Rng& r, int m) {
  switch (m) {
    case 0: return static_cast<float>((r.u01() - 0.5) * 2000);
    case 1: return static_cast<float>((r.u01() - 0.5) * 20);
    case 2: return static_cast<float>(static_cast<long>(r.next() % 81) - 40);
    case 3: return static_cast<float>((r.u01() - 0.5) * 3);
    case 4: return fromf(static_cast<std::uint32_t>(r.next()));
    case 5: return 0.2857142857142857f;
    case 6: return static_cast<float>(static_cast<long>(r.next() % 9) - 4) + 0.5f;
    default: return static_cast<float>(std::ldexp(r.u01() + 0.5, static_cast<int>(r.next() % 80) - 40));
  }
}

static int check_powf(int nt, long millions) {
  std::atomic<long> bad{0}, tot{0};
  std::vector<std::thread> th;
  const long n = millions * 1000000 / nt;
  for (int t = 0; t < nt; ++t)
    th.emplace_back([&, t] {
      Rng r{0xfeedull * (t + 1) + 7};
      for (long i = 0; i < n; ++i) {
        const float a = gen_x(r, static_cast<int>(i % 8)), b = gen_y(r, static_cast<int>((i / 8) % 8));
        const float x = std::pow(a, b), y = g::powf(a, b);
        if (!samef(x, y) && bad++ < 5) std::printf("MISMATCH powf(%a, %a): libm %a mine %a\n", a, b, x, y);
      }
      tot += n;
    });
  for (auto& t : th) t.join();
  std::printf("powf random: %ld pairs, %ld mismatches\n", tot.load(), bad.load());
  // every x for fixed exponents
  const float ys[] = {0.5f, 2.0f, -1.0f, 0.2857142857142857f, 1.4f, -0.3f, 3.0f, 0.25f, 1.0f / 3, 7.0f, -2.5f, 1e-3f, 100.0f, -100.5f, 0.0f, -0.0f, 1.0f, INFINITY, -INFINITY, NAN};
  long bad2 = 0;
  for (float yv : ys) {
    std::atomic<long> b2{0};
    std::vector<std::thread> th2;
    for (int t = 0; t < nt; ++t)
      th2.emplace_back([&, t] {
        for (std::uint64_t u = t; u < (1ull << 32); u += nt) {
          const float a = fromf(static_cast<std::uint32_t>(u));
          const float x = std::pow(a, yv), y = g::powf(a, yv);
          if (!samef(x, y) && b2++ < 3) std::printf("MISMATCH powf(%a, %a): libm %a mine %a\n", a, yv, x, y);
        }
      });
    for (auto& t : th2) t.join();
    std::printf("powf all x, y = %a: %ld mismatches\n", yv, b2.load());
    bad2 += b2;
  }
  // every y for fixed x
  const float xs[] = {0.5f, 2.0f, 10.0f, 1.0001f, 0.9999f, 1e-30f, 1e30f, -2.0f, -0.5f, 1e-40f, 3.0f, 1.5f, 0.0f, -0.0f, INFINITY, -INFINITY, NAN, 1.0f, -1.0f, 287.15f};
  for (float xv : xs) {
    std::atomic<long> b2{0};
    std::vector<std::thread> th2;
    for (int t = 0; t < nt; ++t)
      th2.emplace_back([&, t] {
        for (std::uint64_t u = t; u < (1ull << 32); u += nt) {
          const float b = fromf(static_cast<std::uint32_t>(u));
          const float x = std::pow(xv, b), y = g::powf(xv, b);
          if (!samef(x, y) && b2++ < 3) std::printf("MISMATCH powf(%a, %a): libm %a mine %a\n", xv, b, x, y);
        }
      });
    for (auto& t : th2) t.join();
    std::printf("powf all y, x = %a: %ld mismatches\n", xv, b2.load());
    bad2 += b2;
  }
  return (bad || bad2) ? 1 : 0;
}

int main(int argc, char** argv) {
  const std::string which = argc > 1 ? argv[1] : "all";
  const int nt = argc > 2 ? std::atoi(argv[2]) : 4;
  const long millions = argc > 3 ? std::atol(argv[3]) : 400;
  int rc = 0;
  for (const char* f : {"expf", "logf", "tanf", "sinf", "acosf"})
    if (which == "all" || which == f) rc |= sweep1(f, nt);
  if (which == "all" || which == "powf") rc |= check_powf(nt, millions);
  return rc;
}
