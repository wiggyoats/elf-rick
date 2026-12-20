// gauss (JULES jules/science/soil/gauss_jls_mod.f90).
#include "physics/jules/gauss_jls.hpp"

#include "physics/fortran.hpp"

namespace lfric::physics {

void gauss(int nlevs, int npnts, int soil_pts, bool use_lims, V1<int> soil_index, V2<double> a, V2<double> b,
           V2<double> c, V2<double> d, V2<double> xmin, V2<double> xmax, V2<double> x) {
  A2<double> adash(1, npnts, 1, nlevs), bdash(1, npnts, 1, nlevs), ddash(1, npnts, 1, nlevs);

  for (int n = 1; n <= nlevs; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      x(i, n) = d(i, n);
    }
  }

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    adash(i, nlevs) = a(i, nlevs);
    bdash(i, nlevs) = b(i, nlevs);
    ddash(i, nlevs) = d(i, nlevs);
  }

  for (int n = nlevs - 1; n >= 1; --n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      adash(i, n) = bdash(i, n + 1) * a(i, n);
      bdash(i, n) = bdash(i, n + 1) * b(i, n) - c(i, n) * adash(i, n + 1);
      ddash(i, n) = bdash(i, n + 1) * d(i, n) - c(i, n) * ddash(i, n + 1);
    }
  }

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    if (bdash(i, 1) != 0.0) {
      x(i, 1) = ddash(i, 1) / bdash(i, 1);
    }
    if (use_lims) {
      x(i, 1) = fmax2(x(i, 1), xmin(i, 1));
      x(i, 1) = fmin2(x(i, 1), xmax(i, 1));
    }
  }

  for (int n = 2; n <= nlevs; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      if (bdash(i, n) != 0.0) {
        x(i, n) = (ddash(i, n) - adash(i, n) * x(i, n - 1)) / bdash(i, n);
      }
      if (use_lims) {
        x(i, n) = fmax2(x(i, n), xmin(i, n));
        x(i, n) = fmin2(x(i, n), xmax(i, n));
      }
    }
  }
}

}  // namespace lfric::physics
