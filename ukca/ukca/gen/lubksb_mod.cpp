// lubksb_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/lubksb_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// lubksb (lubksb_mod.f90 lines 47-100)
void lubksb(double* a_p, int n, int np, int* indx_p, double* b_p) {
  V2<double> a{a_p, 1, (np), 1, (np)};
  V1<int> indx{indx_p, 1};
  V1<double> b{b_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LUBKSB";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] double var_sum = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ii = 0;
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    ll = indx(i);
    var_sum = b(ll);
    b(ll) = b(i);
    if ((ii != 0)) {
      { const int _e2 = (i - 1);
      for (j = ii; j <= _e2; ++j) {
        var_sum = (var_sum - (a(i, j) * b(j)));
      } }
    } else if ((var_sum != 0.0)) {
      ii = i;
    }
    b(i) = var_sum;
  } }
  { const int _e3 = 1; const int _s4 = (-1);
  for (i = n; _s4 > 0 ? i <= _e3 : i >= _e3; i += _s4) {
    var_sum = b(i);
    if ((i < n)) {
      { const int _e5 = n;
      for (j = (i + 1); j <= _e5; ++j) {
        var_sum = (var_sum - (a(i, j) * b(j)));
      } }
    }
    b(i) = (var_sum / a(i, i));
  } }
  return;
}

}  // namespace lfric::physics::uk
