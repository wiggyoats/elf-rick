// solar_coefficient_basic (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solar_coefficient_basic.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

// solar_coefficient_basic (solar_coefficient_basic.f90 lines 25-235)
void solar_coefficient_basic(strctrl& control, int n_profile, int i_layer_first, int i_layer_last, double* omega_p, double* asymmetry_p, double* sec_0_p, double* path_div_p, double* sum_p, double* diff_p, double* lambda_p, double* gamma_up_p, double* gamma_down_p, int nd_profile, int id_lt, int id_lb, int id_trs_lt, int id_trs_lb) {
  using rad_pcf::ip_2s_test;
  using rad_pcf::ip_discrete_ord;
  using rad_pcf::ip_eddington;
  using rad_pcf::ip_elsasser;
  using rad_pcf::ip_hemi_mean;
  using rad_pcf::ip_pifm80;
  using rad_pcf::ip_pifm85;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> omega(omega_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> asymmetry(asymmetry_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 2> path_div(path_div_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> sum(sum_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> diff(diff_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> lambda(lambda_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> gamma_up(gamma_up_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> gamma_down(gamma_down_p, 1, nd_profile, id_lt, id_lb);
  constexpr double root_3 = 1.7320508075688772e+00;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLAR_COEFFICIENT_BASIC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> ksi_0; ksi_0.allocate(1, nd_profile, id_lt, id_lb);
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double tol_perturb = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  std::string cmessage(errormessagelength, ' ');
  tol_perturb = (3.2e+01 * std::numeric_limits<double>::epsilon());
  if (control.l_spherical_solar) {
    throw std::runtime_error("solar_coefficient_basic: lines 139-147 not ported (not run in the reference cases)");
  } else {
    { const int _e1 = i_layer_last;
    for (i = i_layer_first; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        if (((std::abs((lambda(l, i) - sec_0(l)))) < tol_perturb)) {
          throw std::runtime_error("solar_coefficient_basic: lines 152-154 not ported (not run in the reference cases)");
        }
      } }
    } }
  }
  if ((((((((control.i_2stream == ip_eddington)) || ((control.i_2stream == ip_elsasser))) || ((control.i_2stream == ip_pifm85))) || ((control.i_2stream == ip_2s_test))) || ((control.i_2stream == ip_hemi_mean))) || ((control.i_2stream == ip_pifm80)))) {
    if (control.l_spherical_solar) {
      throw std::runtime_error("solar_coefficient_basic: lines 168-172 not ported (not run in the reference cases)");
    } else {
      { const int _e3 = i_layer_last;
      for (i = i_layer_first; i <= _e3; ++i) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          ksi_0(l, i) = ((1.5e+00 * asymmetry(l, i)) / sec_0(l));
        } }
      } }
    }
  } else if ((control.i_2stream == ip_discrete_ord)) {
    throw std::runtime_error("solar_coefficient_basic: lines 183-195 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("solar_coefficient_basic: lines 199-202 not ported (not run in the reference cases)");
  }
  if (control.l_spherical_solar) {
    throw std::runtime_error("solar_coefficient_basic: lines 209-218 not ported (not run in the reference cases)");
  } else {
    { const int _e5 = i_layer_last;
    for (i = i_layer_first; i <= _e5; ++i) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        factor = (((0.5e+00 * omega(l, i)) * sec_0(l)) / ((((lambda(l, i) - sec_0(l))) * ((lambda(l, i) + sec_0(l))))));
        gamma_up(l, i) = (factor * (((sum(l, i) - sec_0(l)) - (ksi_0(l, i) * ((diff(l, i) - sec_0(l)))))));
        gamma_down(l, i) = (factor * (((sum(l, i) + sec_0(l)) + (ksi_0(l, i) * ((diff(l, i) + sec_0(l)))))));
      } }
    } }
  }
}

}  // namespace lfric::physics
