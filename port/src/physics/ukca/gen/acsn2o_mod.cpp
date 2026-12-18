// acsn2o_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsn2o_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsn2o (acsn2o_mod.f90 lines 59-136)
void acsn2o(double t, int jpwav, double* wavenm_p, double* an2o_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> an2o{an2o_p, 1};
  const double a1n2o = 68.210230;
  const double a2n2o = (-4.071805);
  const double a3n2o = 4.301146e-2;
  const double a4n2o = (-1.777846e-4);
  const double a5n2o = 2.520672e-7;
  const double b1n2o = 123.401400;
  const double b2n2o = (-2.116255);
  const double b3n2o = 1.111572e-2;
  const double b4n2o = (-1.881058e-5);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSN2O";
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] double tm300 = uninit_value<double>();
  [[maybe_unused]] double lam1 = uninit_value<double>();
  [[maybe_unused]] double lam2 = uninit_value<double>();
  [[maybe_unused]] double lam3 = uninit_value<double>();
  [[maybe_unused]] double lam4 = uninit_value<double>();
  [[maybe_unused]] double arg = uninit_value<double>();
  [[maybe_unused]] double arga = uninit_value<double>();
  [[maybe_unused]] double argb = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = t;
  if ((tc < 194.0)) tc = 194.0;
  if ((tc > 320.0)) tc = 320.0;
  tm300 = (tc - 300.0);
  { const int _e1 = 76;
  for (jw = 44; jw <= _e1; ++jw) {
    lam1 = wavenm(jw);
    lam2 = (lam1 * lam1);
    lam3 = (lam2 * lam1);
    lam4 = (lam3 * lam1);
    arga = ((((a1n2o + (a2n2o * lam1)) + (a3n2o * lam2)) + (a4n2o * lam3)) + (a5n2o * lam4));
    argb = (((b1n2o + (b2n2o * lam1)) + (b3n2o * lam2)) + (b4n2o * lam3));
    arg = (arga + (tm300 * std::exp(argb)));
    an2o(jw) = std::exp(arg);
  } }
  return;
}

}  // namespace lfric::physics::uk
