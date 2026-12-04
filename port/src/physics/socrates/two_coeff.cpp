// two_coeff (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/two_coeff.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/two_coeff_basic.hpp"
#include "physics/socrates/vectlib_mod.hpp"
#include "physics/socrates/solar_coefficient_basic.hpp"
#include "physics/socrates/trans_source_coeff.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

// two_coeff (two_coeff.f90 lines 31-204)
void two_coeff(int& ierr, strctrl& control, int n_profile, int i_layer_first, int i_layer_last, int i_2stream, double* asymmetry_p, double* omega_p, double* tau_dir_p, double* tau_p, int isolir, double* sec_0_p, double* path_div_p, double* trans_p, double* reflect_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, int nd_profile, int id_op_lt, int id_op_lb, int id_trs_lt, int id_trs_lb, int nd_source_coeff) {
  using rad_pcf::ip_solar;
  Fa<double, 2> asymmetry(asymmetry_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> omega(omega_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> tau_dir(tau_dir_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> tau(tau_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 2> path_div(path_div_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> trans(trans_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> reflect(reflect_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> trans_0_dir(trans_0_dir_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> trans_0(trans_0_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 3> source_coeff(source_coeff_p, 1, nd_profile, id_trs_lt, id_trs_lb, 1, nd_source_coeff);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TWO_COEFF";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> lambda; lambda.allocate(1, nd_profile, id_op_lt, id_op_lb);
  [[maybe_unused]] Fal<double, 2> sum; sum.allocate(1, nd_profile, id_op_lt, id_op_lb);
  [[maybe_unused]] Fal<double, 2> diff; diff.allocate(1, nd_profile, id_op_lt, id_op_lb);
  [[maybe_unused]] Fal<double, 2> gamma_up; gamma_up.allocate(1, nd_profile, id_op_lt, id_op_lb);
  [[maybe_unused]] Fal<double, 2> gamma_down; gamma_down.allocate(1, nd_profile, id_op_lt, id_op_lb);
  [[maybe_unused]] Fal<double, 1> temp; temp.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  two_coeff_basic(ierr, n_profile, i_layer_first, i_layer_last, i_2stream, asymmetry.p, omega.p, sum.p, diff.p, nd_profile, id_op_lt, id_op_lb);
  { const int _e1 = i_layer_last;
  for (i = i_layer_first; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      temp(l) = (sum(l, i) * diff(l, i));
    } }
    sqrt_v(n_profile, temp.p, &lambda(1, i));
  } }
  if ((isolir == ip_solar)) {
    solar_coefficient_basic(control, n_profile, i_layer_first, i_layer_last, omega.p, asymmetry.p, sec_0.p, path_div.p, sum.p, diff.p, lambda.p, gamma_up.p, gamma_down.p, nd_profile, id_op_lt, id_op_lb, id_trs_lt, id_trs_lb);
  }
  trans_source_coeff(control, n_profile, i_layer_first, i_layer_last, tau_dir.p, tau.p, sum.p, diff.p, lambda.p, sec_0.p, path_div.p, gamma_up.p, gamma_down.p, trans.p, reflect.p, trans_0_dir.p, trans_0.p, source_coeff.p, nd_profile, id_op_lt, id_op_lb, id_trs_lt, id_trs_lb, nd_source_coeff);
}

}  // namespace lfric::physics
