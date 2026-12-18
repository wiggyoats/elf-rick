// acsf11_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsf11_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsf11 (acsf11_mod.f90 lines 49-105)
void acsf11(double t, double* wavenm_p, double* af11_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> af11{af11_p, 1};
  A1<double> af11t = mk1<double>(1, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.000e+00, 0.000e+00, 0.000e+00, 0.000e+00, 3.139e-19, 2.478e-18, 3.182e-18, 3.168e-18, 3.141e-18, 3.098e-18, 3.042e-18, 3.096e-18, 2.968e-18, 2.765e-18, 2.558e-18, 2.319e-18, 2.107e-18, 1.839e-18, 1.574e-18, 1.332e-18, 1.092e-18, 8.911e-19, 7.221e-19, 5.751e-19, 4.389e-19, 3.340e-19, 2.377e-19, 1.700e-19, 1.171e-19, 7.662e-20, 5.082e-20, 3.184e-20, 1.970e-20, 1.206e-20, 8.000e-21, 4.834e-21, 2.831e-21, 1.629e-21, 9.327e-22, 5.209e-22, 3.013e-22, 1.617e-22, 9.035e-23, 5.427e-23, 3.474e-23, 2.141e-23, 9.102e-24, 1.499e-25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSF11";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] double arg = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = fmin2(t, 300.0);
  tc = fmax2(tc, 210.0);
  { const int _e1 = 72;
  for (jw = 45; jw <= _e1; ++jw) {
    arg = ((1.0e-4 * ((wavenm(jw) - 184.9))) * ((tc - 298.0)));
    af11(jw) = (af11t(jw) * std::exp(arg));
  } }
  return;
}

}  // namespace lfric::physics::uk
