// acsccl4_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsccl4_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsccl4 (acsccl4_mod.f90 lines 60-129)
void acsccl4(double t, int jpwav, double* wavenm_p, double* accl4_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> accl4{accl4_p, 1};
  const double a0 = (-37.104);
  const double a1 = (-5.8218e-1);
  const double a2 = 9.9974e-3;
  const double a3 = (-4.6765e-5);
  const double a4 = 6.8501e-8;
  const double b0 = 1.0739;
  const double b1 = (-1.6275e-2);
  const double b2 = 8.8141e-5;
  const double b3 = (-1.9811e-7);
  const double b4 = 1.5022e-10;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSCCL4";
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double lam = uninit_value<double>();
  [[maybe_unused]] double lam2 = uninit_value<double>();
  [[maybe_unused]] double lam3 = uninit_value<double>();
  [[maybe_unused]] double lam4 = uninit_value<double>();
  [[maybe_unused]] double arg = uninit_value<double>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = t;
  if ((tc > 300.0)) tc = 300.0;
  if ((tc < 210.0)) tc = 210.0;
  { const int _e1 = 79;
  for (jw = 57; jw <= _e1; ++jw) {
    lam = wavenm(jw);
    lam2 = (lam * lam);
    lam3 = (lam * lam2);
    lam4 = (lam * lam3);
    arg = (((((a0 + (a1 * lam)) + (a2 * lam2)) + (a3 * lam3)) + (a4 * lam4)) + (tc * (((((b0 + (b1 * lam)) + (b2 * lam2)) + (b3 * lam3)) + (b4 * lam4)))));
    accl4(jw) = frpow(10.0, arg);
  } }
  return;
}

}  // namespace lfric::physics::uk
