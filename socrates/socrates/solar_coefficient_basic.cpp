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
  using rad_pcf::i_err_fatal;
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
    { const int _e1 = i_layer_last;
    for (i = i_layer_first; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        if ((std::abs((lambda(l, i) - path_div(l, i))) < tol_perturb)) {
          sum(l, i) = (((1.0e+00 + tol_perturb)) * sum(l, i));
          diff(l, i) = (((1.0e+00 + tol_perturb)) * diff(l, i));
          lambda(l, i) = (((1.0e+00 + tol_perturb)) * lambda(l, i));
        }
      } }
    } }
  } else {
    { const int _e3 = i_layer_last;
    for (i = i_layer_first; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        if (((std::abs((lambda(l, i) - sec_0(l)))) < tol_perturb)) {
          sum(l, i) = (((1.0e+00 + tol_perturb)) * sum(l, i));
          diff(l, i) = (((1.0e+00 + tol_perturb)) * diff(l, i));
          lambda(l, i) = (((1.0e+00 + tol_perturb)) * lambda(l, i));
        }
      } }
    } }
  }
  if ((((((((control.i_2stream == ip_eddington)) || ((control.i_2stream == ip_elsasser))) || ((control.i_2stream == ip_pifm85))) || ((control.i_2stream == ip_2s_test))) || ((control.i_2stream == ip_hemi_mean))) || ((control.i_2stream == ip_pifm80)))) {
    if (control.l_spherical_solar) {
      { const int _e5 = i_layer_last;
      for (i = i_layer_first; i <= _e5; ++i) {
        { const int _e6 = n_profile;
        for (l = 1; l <= _e6; ++l) {
          ksi_0(l, i) = ((1.5e+00 * asymmetry(l, i)) / path_div(l, i));
        } }
      } }
    } else {
      { const int _e7 = i_layer_last;
      for (i = i_layer_first; i <= _e7; ++i) {
        { const int _e8 = n_profile;
        for (l = 1; l <= _e8; ++l) {
          ksi_0(l, i) = ((1.5e+00 * asymmetry(l, i)) / sec_0(l));
        } }
      } }
    }
  } else if ((control.i_2stream == ip_discrete_ord)) {
    if (control.l_spherical_solar) {
      { const int _e9 = i_layer_last;
      for (i = i_layer_first; i <= _e9; ++i) {
        { const int _e10 = n_profile;
        for (l = 1; l <= _e10; ++l) {
          ksi_0(l, i) = ((root_3 * asymmetry(l, i)) / path_div(l, i));
        } }
      } }
    } else {
      { const int _e11 = i_layer_last;
      for (i = i_layer_first; i <= _e11; ++i) {
        { const int _e12 = n_profile;
        for (l = 1; l <= _e12; ++l) {
          ksi_0(l, i) = ((root_3 * asymmetry(l, i)) / sec_0(l));
        } }
      } }
    }
  } else {
    cmessage = (std::string("*** Error: An illegal solar two-stream scheme has ") + std::string("been selected."));
    ierr = i_err_fatal;
    throw std::runtime_error("solar_coefficient_basic: error exit (ereport): " + ftrim(cmessage));
  }
  if (control.l_spherical_solar) {
    { const int _e13 = i_layer_last;
    for (i = i_layer_first; i <= _e13; ++i) {
      { const int _e14 = n_profile;
      for (l = 1; l <= _e14; ++l) {
        factor = (((0.5e+00 * omega(l, i)) * path_div(l, i)) / ((((lambda(l, i) - path_div(l, i))) * ((lambda(l, i) + path_div(l, i))))));
        gamma_up(l, i) = (factor * (((sum(l, i) - path_div(l, i)) - (ksi_0(l, i) * ((diff(l, i) - path_div(l, i)))))));
        gamma_down(l, i) = (factor * (((sum(l, i) + path_div(l, i)) + (ksi_0(l, i) * ((diff(l, i) + path_div(l, i)))))));
      } }
    } }
  } else {
    { const int _e15 = i_layer_last;
    for (i = i_layer_first; i <= _e15; ++i) {
      { const int _e16 = n_profile;
      for (l = 1; l <= _e16; ++l) {
        factor = (((0.5e+00 * omega(l, i)) * sec_0(l)) / ((((lambda(l, i) - sec_0(l))) * ((lambda(l, i) + sec_0(l))))));
        gamma_up(l, i) = (factor * (((sum(l, i) - sec_0(l)) - (ksi_0(l, i) * ((diff(l, i) - sec_0(l)))))));
        gamma_down(l, i) = (factor * (((sum(l, i) + sec_0(l)) + (ksi_0(l, i) * ((diff(l, i) + sec_0(l)))))));
      } }
    } }
  }
}

}  // namespace lfric::physics
