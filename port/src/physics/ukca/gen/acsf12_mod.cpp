// acsf12_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsf12_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsf12 (acsf12_mod.f90 lines 46-98)
void acsf12(double t, double* wavenm_p, double* af12_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> af12{af12_p, 1};
  A1<double> af12t = mk1<double>(1, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.000e+00, 0.000e+00, 0.000e+00, 0.000e+00, 9.716e-20, 8.639e-19, 1.370e-18, 1.630e-18, 1.752e-18, 1.846e-18, 1.894e-18, 1.778e-18, 1.655e-18, 1.515e-18, 1.312e-18, 1.030e-18, 8.615e-19, 6.682e-19, 4.953e-19, 3.567e-19, 2.494e-19, 1.659e-19, 1.088e-19, 7.081e-20, 4.327e-20, 2.667e-20, 1.753e-20, 9.740e-21, 5.336e-21, 2.976e-21, 2.572e-21, 3.840e-21, 5.644e-22, 3.270e-22, 1.769e-22, 8.850e-23, 4.328e-23, 2.236e-23, 1.040e-23, 3.751e-24, 1.146e-24, 0.000e+00, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSF12";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] double arg = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = fmin2(t, 300.0);
  tc = fmax2(t, 210.0);
  { const int _e1 = 71;
  for (jw = 45; jw <= _e1; ++jw) {
    arg = ((4.1e-4 * ((wavenm(jw) - 184.9))) * ((tc - 298.0)));
    af12(jw) = (af12t(jw) * std::exp(arg));
  } }
  return;
}

}  // namespace lfric::physics::uk
