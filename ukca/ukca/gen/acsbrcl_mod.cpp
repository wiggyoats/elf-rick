// acsbrcl_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsbrcl_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"

namespace lfric::physics::uk {

// acsbrcl (acsbrcl_mod.f90 lines 50-111)
void acsbrcl(double temp, int jpwav, double* wavenm_p, double* abrcl_p) {
  using ukca_config_constants_mod::boltzmann;
  V1<double> wavenm{wavenm_p, 1};
  V1<double> abrcl{abrcl_p, 1};
  const double a1 = 7.34e-20;
  const double a2 = 4.35e-19;
  const double a3 = 1.12e-19;
  const double b1 = 68.6;
  const double b2 = 123.6;
  const double b3 = 84.8;
  const double c1 = 227.6;
  const double c2 = 372.5;
  const double c3 = 442.4;
  const double we = 443.1;
  const double h = 6.63e-34;
  const double c = 3.0e10;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSBRCL";
  [[maybe_unused]] double lam = uninit_value<double>();
  [[maybe_unused]] double tant = uninit_value<double>();
  [[maybe_unused]] double tc = uninit_value<double>();
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  tc = temp;
  tc = fmin2(tc, 300.0);
  tc = fmax2(tc, 200.0);
  tant = std::tanh((((h * c) * we) / (((2.0 * boltzmann) * tc))));
  { const int _e1 = 136;
  for (jw = 60; jw <= _e1; ++jw) {
    lam = wavenm(jw);
    abrcl(jw) = ((((a1 * std::sqrt(tant)) * std::exp((-((b1 * tant) * frpow((std::log((c1 / lam))), 2.0))))) + ((a2 * std::sqrt(tant)) * std::exp((-((b2 * tant) * frpow((std::log((c2 / lam))), 2.0)))))) + ((a3 * std::sqrt(tant)) * std::exp((-((b3 * tant) * frpow((std::log((c3 / lam))), 2.0))))));
  } }
  return;
}

}  // namespace lfric::physics::uk
