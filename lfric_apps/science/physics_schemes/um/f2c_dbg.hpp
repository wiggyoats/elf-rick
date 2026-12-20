// Debug dumps of routine arguments (enabled only in the debug build of the conv_gr port, see f2c/dbg.md).
#pragma once

#include <cstdio>
#include <cstdlib>

namespace lfric::physics::dbg {

inline int call_no = 0;
inline FILE* fp = nullptr;
inline bool active() { return call_no >= 1 && call_no <= 2; }
inline void open() {
  if (!fp) fp = std::fopen("dbg_c.txt", "w");
}
inline void next(int n) {
  open();
  call_no = n;
  std::fprintf(fp, "CALL %d\n%d\n", 1, n);
}
inline void d(const char* name, const double* x, long n) {
  if (!active() || !x) return;
  open();
  std::fprintf(fp, "%s %ld\n", name, n);
  for (long i = 0; i < n; ++i) std::fprintf(fp, "%.17E ", x[i]);
  std::fprintf(fp, "\n");
}
inline void i(const char* name, const int* x, long n) {
  if (!active() || !x) return;
  open();
  std::fprintf(fp, "%s %ld\n", name, n);
  for (long k = 0; k < n; ++k) std::fprintf(fp, "%d ", x[k]);
  std::fprintf(fp, "\n");
}
inline void l(const char* name, const unsigned char* x, long n) {
  if (!active() || !x) return;
  open();
  std::fprintf(fp, "%s %ld\n", name, n);
  for (long k = 0; k < n; ++k) std::fprintf(fp, "%d ", x[k] ? 1 : 0);
  std::fprintf(fp, "\n");
}
template <class F>
struct Guard {
  F f;
  ~Guard() { f(); }
};
template <class F>
Guard<F> guard(F f) { return Guard<F>{f}; }

}  // namespace lfric::physics::dbg
