// acsn2o5_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsn2o5_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsn2o5 (acsn2o5_mod.f90 lines 57-108)
void acsn2o5(double t, int jpwav, double* wavenm_p, double* an2o5_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> an2o5{an2o5_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSN2O5";
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double lam = uninit_value<double>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] double arg = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = t;
  if ((tc < 225.0)) tc = 225.0;
  if ((tc > 300.0)) tc = 300.0;
  { const int _e1 = 109;
  for (jw = 89; jw <= _e1; ++jw) {
    lam = wavenm(jw);
    arg = (2.735 + ((((4728.5 - (17.127 * lam))) / tc)));
    an2o5(jw) = (1.0e-20 * std::exp(arg));
  } }
  return;
}

}  // namespace lfric::physics::uk
