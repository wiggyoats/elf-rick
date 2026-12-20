// ludcmp_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ludcmp_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// ludcmp (ludcmp_mod.f90 lines 47-149)
void ludcmp(double* a_p, int n, int np, int* indx_p, double& d) {
  V2<double> a{a_p, 1, (np), 1, (np)};
  V1<int> indx{indx_p, 1};
  const int nmax = 100;
  const double var_tiny = 1.0e-20;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LUDCMP";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int imax = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] double aamax = uninit_value<double>();
  [[maybe_unused]] double dum = uninit_value<double>();
  [[maybe_unused]] double var_sum = uninit_value<double>();
  [[maybe_unused]] A1<double> vv(1, nmax);
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  d = 1.0;
  { const int _e1 = n;
  for (i = 1; i <= _e1; ++i) {
    aamax = 0.0;
    { const int _e2 = n;
    for (j = 1; j <= _e2; ++j) {
      if ((std::abs(a(i, j)) > aamax)) aamax = std::abs(a(i, j));
    } }
    if ((aamax == 0.0)) {
      throw std::runtime_error("ludcmp: lines 95-97 not ported (not run in the BOMEX reference)");
    }
    vv(i) = (1.0 / aamax);
  } }
  { const int _e3 = n;
  for (j = 1; j <= _e3; ++j) {
    if ((j > 1)) {
      { const int _e4 = (j - 1);
      for (i = 1; i <= _e4; ++i) {
        var_sum = a(i, j);
        if ((i > 1)) {
          { const int _e5 = (i - 1);
          for (k = 1; k <= _e5; ++k) {
            var_sum = (var_sum - (a(i, k) * a(k, j)));
          } }
          a(i, j) = var_sum;
        }
      } }
    }
    aamax = 0.0;
    { const int _e6 = n;
    for (i = j; i <= _e6; ++i) {
      var_sum = a(i, j);
      if ((j > 1)) {
        { const int _e7 = (j - 1);
        for (k = 1; k <= _e7; ++k) {
          var_sum = (var_sum - (a(i, k) * a(k, j)));
        } }
        a(i, j) = var_sum;
      }
      dum = (vv(i) * std::abs(var_sum));
      if ((dum >= aamax)) {
        imax = i;
        aamax = dum;
      }
    } }
    if ((j != imax)) {
      throw std::runtime_error("ludcmp: lines 129-135 not ported (not run in the BOMEX reference)");
    }
    indx(j) = imax;
    if ((j != n)) {
      if ((a(j, j) == 0.0)) a(j, j) = var_tiny;
      dum = (1.0 / a(j, j));
      { const int _e8 = n;
      for (i = (j + 1); i <= _e8; ++i) {
        a(i, j) = (a(i, j) * dum);
      } }
    }
  } }
  if ((a(n, n) == 0.0)) a(n, n) = var_tiny;
  return;
}

}  // namespace lfric::physics::uk
