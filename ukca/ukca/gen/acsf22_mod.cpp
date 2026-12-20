// acsf22_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsf22_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsf22 (acsf22_mod.f90 lines 57-121)
void acsf22(double t, int jpwav, double* wavenm_p, double* af22_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> af22{af22_p, 1};
  const double a0 = (-106.029);
  const double a1 = 1.5038;
  const double a2 = (-8.2476e-3);
  const double a3 = 1.4206e-5;
  const double b0 = (-1.3399e-1);
  const double b1 = 2.7405e-3;
  const double b2 = (-1.8028e-5);
  const double b3 = 3.8504e-8;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSF22";
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] double lam = uninit_value<double>();
  [[maybe_unused]] double lam2 = uninit_value<double>();
  [[maybe_unused]] double lam3 = uninit_value<double>();
  [[maybe_unused]] double arg = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = t;
  if ((tc > 300.0)) tc = 300.0;
  if ((tc < 210.0)) tc = 210.0;
  { const int _e1 = 61;
  for (jw = 45; jw <= _e1; ++jw) {
    lam = wavenm(jw);
    lam2 = (lam * lam);
    lam3 = (lam * lam2);
    arg = ((((a0 + (a1 * lam)) + (a2 * lam2)) + (a3 * lam3)) + (tc * ((((b0 + (b1 * lam)) + (b2 * lam2)) + (b3 * lam3)))));
    af22(jw) = frpow(10.0, arg);
  } }
  return;
}

}  // namespace lfric::physics::uk
