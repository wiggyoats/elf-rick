// planck_flux_band_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/planck_flux_band_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/interp1d.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// planck_flux_band (planck_flux_band_mod.f90 lines 29-61)
double planck_flux_band(strspecdata& spectrum, int i_band, double temperature) {
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double t_ratio = uninit_value<double>();
  double planck_flux_band = uninit_value<double>();
  t_ratio = (temperature / spectrum.planck.t_ref_planck);
  if (spectrum.planck.l_planck_tbl) {
    planck_flux_band = interp1d(spectrum.planck.theta_planck_tbl.p, spectrum.planck.thermal_coeff.sec<1>(RG(spectrum.planck.thermal_coeff.lbound(1), spectrum.planck.thermal_coeff.ubound(1), 1), IX(i_band)).p, t_ratio, spectrum.dim.nd_thermal_coeff);
  } else {
    planck_flux_band = spectrum.planck.thermal_coeff(spectrum.planck.n_deg_fit, i_band);
    { const int _e1 = 0; const int _s2 = (-1);
    for (j = (spectrum.planck.n_deg_fit - 1); _s2 > 0 ? j <= _e1 : j >= _e1; j += _s2) {
      planck_flux_band = ((planck_flux_band * t_ratio) + spectrum.planck.thermal_coeff(j, i_band));
    } }
  }
  return planck_flux_band;
}

}  // namespace lfric::physics
