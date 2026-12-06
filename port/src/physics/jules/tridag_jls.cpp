// tridag (JULES jules/science/snow/tridag_mod.f90).
#include "physics/jules/tridag_jls.hpp"

namespace lfric::physics {

void tridag(int nvec, int nmax, V1<double> a, V1<double> b, V1<double> c, V1<double> r, V1<double> s) {
  (void)nmax;
  A1<double> gamm(1, nvec);  // gamm(nvec): gamm(1) is never read
  double beta = b(1);
  s(1) = r(1) / beta;
  for (int n = 2; n <= nvec; ++n) {
    gamm(n) = c(n - 1) / beta;
    beta = b(n) - a(n) * gamm(n);
    s(n) = (r(n) - a(n) * s(n - 1)) / beta;
  }
  for (int n = nvec - 1; n >= 1; --n) s(n) = s(n) - gamm(n + 1) * s(n + 1);
}

}  // namespace lfric::physics
