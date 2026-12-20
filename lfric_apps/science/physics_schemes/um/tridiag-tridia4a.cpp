// tridiag-tridia4a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/tridiag-tridia4a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

// tridiag (tridiag-tridia4a.f90 lines 30-101)
void tridiag(double* a_p, double* b_p, double* c_p, double* r_p, double* u_p, int n) {
  V1<double> a{a_p, 1};
  V1<double> b{b_p, 1};
  V1<double> c{c_p, 1};
  V1<double> r{r_p, 1};
  V1<double> u{u_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "TRIDIAG";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] A1<double> gam(1, n);
  [[maybe_unused]] double bet = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  bet = b(1);
  u(1) = (r(1) / bet);
  { const int _e1 = n;
  for (j = 2; j <= _e1; ++j) {
    gam(j) = (c((j - 1)) / bet);
    bet = (b(j) - (a(j) * gam(j)));
    u(j) = (((r(j) - (a(j) * u((j - 1))))) / bet);
  } }
  { const int _e2 = 1; const int _s3 = (-1);
  for (j = (n - 1); _s3 > 0 ? j <= _e2 : j >= _e2; j += _s3) {
    u(j) = (u(j) - (gam((j + 1)) * u((j + 1))));
  } }
  return;
}

}  // namespace lfric::physics
