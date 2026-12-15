// acsmc_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsmc_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsmc (acsmc_mod.f90 lines 57-125)
void acsmc(double t, int jpwav, double* wavenm_p, double* amc_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> amc{amc_p, 1};
  const double a0 = (-299.80);
  const double a1 = 5.1047;
  const double a2 = (-3.363e-2);
  const double a3 = 9.5805e-5;
  const double a4 = (-1.0135e-7);
  const double b0 = (-7.1727);
  const double b1 = 1.4837e-1;
  const double b2 = (-1.1463e-3);
  const double b3 = 3.9188e-6;
  const double b4 = (-4.9994e-9);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSMC";
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] double lam = uninit_value<double>();
  [[maybe_unused]] double lam2 = uninit_value<double>();
  [[maybe_unused]] double lam3 = uninit_value<double>();
  [[maybe_unused]] double lam4 = uninit_value<double>();
  [[maybe_unused]] double arg = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = t;
  if ((tc > 300.0)) tc = 300.0;
  if ((tc < 210.0)) tc = 210.0;
  { const int _e1 = 67;
  for (jw = 45; jw <= _e1; ++jw) {
    lam = wavenm(jw);
    lam2 = (lam * lam);
    lam3 = (lam * lam2);
    lam4 = (lam * lam3);
    arg = (((((a0 + (a1 * lam)) + (a2 * lam2)) + (a3 * lam3)) + (a4 * lam4)) + (tc * (((((b0 + (b1 * lam)) + (b2 * lam2)) + (b3 * lam3)) + (b4 * lam4)))));
    amc(jw) = frpow(10.0, arg);
  } }
  return;
}

}  // namespace lfric::physics::uk
