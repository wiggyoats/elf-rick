// Argument dumps for f2c debugging builds (f2c.py with F2C_DUMP): the C++ side of
// reference/kcap/dbg/f2c_dbg_mod.f90, same file format. Writes to $F2C_DBG_FILE (unset: nothing).
#pragma once

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <utility>
#include <vector>

namespace lfric::physics::dbg {

inline std::FILE* file() {
  static std::FILE* f = [] {
    const char* fn = std::getenv("F2C_DBG_FILE");
    return fn && *fn ? std::fopen(fn, "wb") : nullptr;
  }();
  return f;
}

inline void head(const char* tag, int t, long n) {
  std::FILE* f = file();
  const std::int32_t l = std::int32_t(std::strlen(tag)), tt = t, nn = std::int32_t(n);
  std::fwrite(&l, 4, 1, f);
  std::fwrite(tag, 1, std::size_t(l), f);
  std::fwrite(&tt, 4, 1, f);
  std::fwrite(&nn, 4, 1, f);
}

inline void d(const char* tag, const double* a, long n) {
  if (!file()) return;
  head(tag, 1, n);
  if (n > 0) std::fwrite(a, 8, std::size_t(n), file());
}

inline void i(const char* tag, const int* a, long n) {
  if (!file()) return;
  head(tag, 3, n);
  if (n > 0) std::fwrite(a, 4, std::size_t(n), file());
}

template <class L>
inline void l(const char* tag, const L* a, long n) {
  if (!file()) return;
  head(tag, 5, n);
  std::vector<std::int32_t> v(std::size_t(n > 0 ? n : 0));
  for (long k = 0; k < n; ++k) v[std::size_t(k)] = a[k] ? 1 : 0;
  if (n > 0) std::fwrite(v.data(), 4, std::size_t(n), file());
}

template <class F>
struct Guard {
  F f;
  ~Guard() { f(); }
};
template <class F>
Guard<F> guard(F f) { return Guard<F>{std::move(f)}; }

}  // namespace lfric::physics::dbg
