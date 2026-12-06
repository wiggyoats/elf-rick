// trans_source_coeff (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/trans_source_coeff.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/vectlib_mod.hpp"
#include "physics/socrates/def_control.hpp"

namespace lfric::physics {

// trans_source_coeff (trans_source_coeff.f90 lines 25-279)
void trans_source_coeff(strctrl& control, int n_profile, int i_layer_first, int i_layer_last, double* tau_dir_p, double* tau_p, double* sum_p, double* diff_p, double* lambda_p, double* sec_0_p, double* path_div_p, double* gamma_up_p, double* gamma_down_p, double* trans_p, double* reflect_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, int nd_profile, int id_op_lt, int id_op_lb, int id_trs_lt, int id_trs_lb, int nd_source_coeff) {
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_scf_solar_up;
  using rad_pcf::ip_scf_solar_down;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::ip_scf_ir_1d;
  using rad_pcf::ip_scf_ir_2d;
  Fa<double, 2> tau_dir(tau_dir_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> tau(tau_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> sum(sum_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> diff(diff_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> lambda(lambda_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 2> path_div(path_div_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> gamma_up(gamma_up_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> gamma_down(gamma_down_p, 1, nd_profile, id_op_lt, id_op_lb);
  Fa<double, 2> trans(trans_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> reflect(reflect_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> trans_0_dir(trans_0_dir_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 2> trans_0(trans_0_p, 1, nd_profile, id_trs_lt, id_trs_lb);
  Fa<double, 3> source_coeff(source_coeff_p, 1, nd_profile, id_trs_lt, id_trs_lb, 1, nd_source_coeff);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TRANS_SOURCE_COEFF";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double gamma = uninit_value<double>();
  [[maybe_unused]] double exponential = uninit_value<double>();
  [[maybe_unused]] double gamma2 = uninit_value<double>();
  [[maybe_unused]] double exponential2 = uninit_value<double>();
  [[maybe_unused]] double sq_eps_r = uninit_value<double>();
  [[maybe_unused]] double tmp_inv = uninit_value<double>();
  [[maybe_unused]] double tol = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> temp; temp.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> temp_in; temp_in.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  sq_eps_r = std::sqrt(std::numeric_limits<double>::epsilon());
  tol = std::sqrt(sq_eps_r);
  { const int _e1 = i_layer_last;
  for (i = i_layer_first; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      temp_in(l) = (-(lambda(l, i) * tau(l, i)));
    } }
    exp_v(n_profile, temp_in.p, temp.p);
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      exponential = temp(l);
      exponential2 = (exponential * exponential);
      gamma = (((sum(l, i) - lambda(l, i))) / ((sum(l, i) + lambda(l, i))));
      gamma2 = (gamma * gamma);
      tmp_inv = (1.0 / ((1.0 - (exponential2 * gamma2))));
      trans(l, i) = ((exponential * ((1.0 - gamma2))) * tmp_inv);
      reflect(l, i) = ((gamma * ((1.0 - exponential2))) * tmp_inv);
    } }
  } }
  if ((control.isolir == ip_solar)) {
    if (control.l_spherical_solar) {
      { const int _e4 = i_layer_last;
      for (i = i_layer_first; i <= _e4; ++i) {
        { const int _e5 = n_profile;
        for (l = 1; l <= _e5; ++l) {
          temp(l) = (-(tau(l, i) * path_div(l, i)));
        } }
        exp_v(n_profile, temp.p, &trans_0(1, i));
        { const int _e6 = n_profile;
        for (l = 1; l <= _e6; ++l) {
          source_coeff(l, i, ip_scf_solar_up) = ((gamma_up(l, i) - (reflect(l, i) * gamma_down(l, i))) - ((gamma_up(l, i) * trans(l, i)) * trans_0(l, i)));
          source_coeff(l, i, ip_scf_solar_down) = ((trans_0(l, i) * ((gamma_down(l, i) - (gamma_up(l, i) * reflect(l, i))))) - (gamma_down(l, i) * trans(l, i)));
        } }
      } }
    } else {
      { const int _e7 = i_layer_last;
      for (i = i_layer_first; i <= _e7; ++i) {
        { const int _e8 = n_profile;
        for (l = 1; l <= _e8; ++l) {
          temp(l) = (-(tau(l, i) * sec_0(l)));
        } }
        exp_v(n_profile, temp.p, &trans_0(1, i));
        if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
          { const int _e9 = n_profile;
          for (l = 1; l <= _e9; ++l) {
            temp(l) = (-(tau_dir(l, i) * sec_0(l)));
          } }
          exp_v(n_profile, temp.p, &trans_0_dir(1, i));
        }
        { const int _e10 = n_profile;
        for (l = 1; l <= _e10; ++l) {
          source_coeff(l, i, ip_scf_solar_up) = (((gamma_up(l, i) - (reflect(l, i) * ((1.0 + gamma_down(l, i)))))) - ((gamma_up(l, i) * trans(l, i)) * trans_0(l, i)));
          source_coeff(l, i, ip_scf_solar_down) = ((trans_0(l, i) * (((1.0 + gamma_down(l, i)) - (gamma_up(l, i) * reflect(l, i))))) - (((1.0 + gamma_down(l, i))) * trans(l, i)));
        } }
      } }
    }
  } else if ((control.isolir == ip_infra_red)) {
    { const int _e11 = i_layer_last;
    for (i = i_layer_first; i <= _e11; ++i) {
      { const int _e12 = n_profile;
      for (l = 1; l <= _e12; ++l) {
        source_coeff(l, i, ip_scf_ir_1d) = (((((1.0 - trans(l, i)) + reflect(l, i)) + sq_eps_r)) / ((sq_eps_r + (tau(l, i) * sum(l, i)))));
      } }
    } }
    if (control.l_ir_source_quad) {
      { const int _e13 = i_layer_last;
      for (i = i_layer_first; i <= _e13; ++i) {
        { const int _e14 = n_profile;
        for (l = 1; l <= _e14; ++l) {
          if ((tau(l, i) > tol)) {
            source_coeff(l, i, ip_scf_ir_2d) = (-((2.0 * ((((1.0 - trans(l, i)) - reflect(l, i)) + sq_eps_r))) / (((diff(l, i) * tau(l, i)) + sq_eps_r))));
          } else {
            source_coeff(l, i, ip_scf_ir_2d) = ((-2.0) + (diff(l, i) * tau(l, i)));
          }
          source_coeff(l, i, ip_scf_ir_2d) = (-(((((1.0 + reflect(l, i)) + trans(l, i)) + source_coeff(l, i, ip_scf_ir_2d))) / (((sum(l, i) * tau(l, i)) + sq_eps_r))));
        } }
      } }
    }
  }
}

}  // namespace lfric::physics
