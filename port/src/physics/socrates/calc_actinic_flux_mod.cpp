// calc_actinic_flux_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_actinic_flux_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

// calc_actinic_flux (calc_actinic_flux_mod.f90 lines 27-181)
void calc_actinic_flux(strctrl& control, strsphcomp& sph_comp, strsphcommon& sph_common, int n_profile, int n_layer, double* tau_abs_p, double* flux_total_p, double* flux_direct_p, double* sec_0_p, lg l_scale_solar, double* adjust_solar_ke_p, double* actinic_flux_p, int nd_profile, int nd_layer) {
  Fa<double, 2> tau_abs(tau_abs_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> actinic_flux(actinic_flux_p, 1, nd_profile, 1, nd_layer);
  constexpr double tol = 0x1p-26;  // sqrt(epsilon(1.0_r_def)) = 2**-26 exactly
  constexpr double tol_ke = 0.1;
  constexpr double tiny_real = std::numeric_limits<double>::min();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double adjust_tau = uninit_value<double>();
  if (control.l_spherical_solar) {
    if (l_scale_solar) {
      { const int _e1 = n_layer;
      for (i = 1; i <= _e1; ++i) {
        { const int _e2 = n_profile;
        for (l = 1; l <= _e2; ++l) {
          adjust_tau = (std::log(fmax2(adjust_solar_ke(l, i), tiny_real)) / sph_common.path_div(l, i));
          if (((tau_abs(l, i) - adjust_tau) > tol)) {
            if (((std::abs(adjust_tau) / tau_abs(l, i)) < tol_ke)) {
              actinic_flux(l, i) = ((((((sph_comp.flux_direct_div(l, i) + flux_total(l, ((2 * i) + 1))) - flux_total(l, ((2 * i) - 1))) + flux_total(l, (2 * i))) - flux_total(l, ((2 * i) + 2)))) / ((tau_abs(l, i) - adjust_tau)));
            } else {
              actinic_flux(l, i) = ((2.0 * ((flux_total(l, ((2 * i) + 1)) + flux_total(l, (2 * i))))) + ((sph_comp.flux_direct(l, i) * ((1.0 - (adjust_solar_ke(l, i) * std::exp((-(tau_abs(l, i) * sph_common.path_div(l, i)))))))) / ((sph_common.path_div(l, i) * ((tau_abs(l, i) - adjust_tau))))));
            }
          } else {
            actinic_flux(l, i) = (((2.0 * flux_total(l, ((2 * i) + 1))) + (2.0 * flux_total(l, (2 * i)))) + sph_comp.flux_direct(l, i));
          }
        } }
      } }
    } else {
      { const int _e3 = n_layer;
      for (i = 1; i <= _e3; ++i) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          if ((tau_abs(l, i) > tol)) {
            actinic_flux(l, i) = ((((((sph_comp.flux_direct_div(l, i) + flux_total(l, ((2 * i) + 1))) - flux_total(l, ((2 * i) - 1))) + flux_total(l, (2 * i))) - flux_total(l, ((2 * i) + 2)))) / tau_abs(l, i));
          } else {
            actinic_flux(l, i) = (((2.0 * flux_total(l, ((2 * i) + 1))) + (2.0 * flux_total(l, (2 * i)))) + sph_comp.flux_direct(l, i));
          }
        } }
      } }
    }
  } else {
    if (l_scale_solar) {
      { const int _e5 = n_layer;
      for (i = 1; i <= _e5; ++i) {
        { const int _e6 = n_profile;
        for (l = 1; l <= _e6; ++l) {
          adjust_tau = (std::log(fmax2(adjust_solar_ke(l, i), tiny_real)) / sec_0(l));
          if (((tau_abs(l, i) - adjust_tau) > tol)) {
            if (((std::abs(adjust_tau) / tau_abs(l, i)) < tol_ke)) {
              actinic_flux(l, i) = (((((flux_total(l, ((2 * i) + 1)) - flux_total(l, ((2 * i) - 1))) + flux_total(l, (2 * i))) - flux_total(l, ((2 * i) + 2)))) / ((tau_abs(l, i) - adjust_tau)));
            } else {
              actinic_flux(l, i) = ((2.0 * (((flux_total(l, ((2 * i) + 1)) + flux_total(l, (2 * i))) - flux_direct(l, (i - 1))))) + ((flux_direct(l, (i - 1)) * ((1.0 - (adjust_solar_ke(l, i) * std::exp((-(tau_abs(l, i) * sec_0(l)))))))) / ((tau_abs(l, i) - adjust_tau))));
            }
          } else {
            actinic_flux(l, i) = (((2.0 * flux_total(l, ((2 * i) + 1))) + (2.0 * flux_total(l, (2 * i)))) + (flux_direct(l, (i - 1)) * ((sec_0(l) - 2.0))));
          }
        } }
      } }
    } else {
      { const int _e7 = n_layer;
      for (i = 1; i <= _e7; ++i) {
        { const int _e8 = n_profile;
        for (l = 1; l <= _e8; ++l) {
          if ((tau_abs(l, i) > tol)) {
            actinic_flux(l, i) = (((((flux_total(l, ((2 * i) + 1)) - flux_total(l, ((2 * i) - 1))) + flux_total(l, (2 * i))) - flux_total(l, ((2 * i) + 2)))) / tau_abs(l, i));
          } else {
            actinic_flux(l, i) = (((2.0 * flux_total(l, ((2 * i) + 1))) + (2.0 * flux_total(l, (2 * i)))) + (flux_direct(l, (i - 1)) * ((sec_0(l) - 2.0))));
          }
        } }
      } }
    }
  }
}

}  // namespace lfric::physics
