// acsh2o2_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsh2o2_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// acsh2o2 (acsh2o2_mod.f90 lines 47-117)
void acsh2o2(double temp, int jpwav, double* wavenm_p, double* ah2o2_p) {
  V1<double> wavenm{wavenm_p, 1};
  V1<double> ah2o2{ah2o2_p, 1};
  const double a0 = 6.4761e4;
  const double a1 = (-9.2170972e2);
  const double a2 = 4.535649;
  const double a3 = (-4.4589016e-3);
  const double a4 = (-4.035101e-5);
  const double a5 = 1.6878206e-7;
  const double a6 = (-2.652014e-10);
  const double a7 = 1.5534675e-13;
  const double b0 = 6.8123e3;
  const double b1 = (-5.1351e1);
  const double b2 = 1.1522e-1;
  const double b3 = (-3.0493e-5);
  const double b4 = (-1.0924e-7);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSH2O2";
  [[maybe_unused]] double chi = uninit_value<double>();
  [[maybe_unused]] double lam = uninit_value<double>();
  [[maybe_unused]] double lam2 = uninit_value<double>();
  [[maybe_unused]] double lam3 = uninit_value<double>();
  [[maybe_unused]] double lam4 = uninit_value<double>();
  [[maybe_unused]] double lam5 = uninit_value<double>();
  [[maybe_unused]] double lam6 = uninit_value<double>();
  [[maybe_unused]] double lam7 = uninit_value<double>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = temp;
  if ((tc > 400.0)) tc = 400.0;
  if ((tc < 200.0)) tc = 200.0;
  chi = (1.0 / ((1.0 + std::exp((-(1265.0 / tc))))));
  { const int _e1 = 103;
  for (jw = 83; jw <= _e1; ++jw) {
    lam = wavenm(jw);
    lam2 = (lam * lam);
    lam3 = (lam * lam2);
    lam4 = (lam * lam3);
    lam5 = (lam * lam4);
    lam6 = (lam * lam5);
    lam7 = (lam * lam6);
    ah2o2(jw) = (1.0e-21 * (((chi * ((((((((a0 + (a1 * lam)) + (a2 * lam2)) + (a3 * lam3)) + (a4 * lam4)) + (a5 * lam5)) + (a6 * lam6)) + (a7 * lam7)))) + (((1.0 - chi)) * (((((b0 + (b1 * lam)) + (b2 * lam2)) + (b3 * lam3)) + (b4 * lam4)))))));
  } }
  return;
}

}  // namespace lfric::physics::uk
