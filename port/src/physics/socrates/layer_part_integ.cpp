// layer_part_integ (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/layer_part_integ.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// layer_part_integ (layer_part_integ.f90 lines 36-405)
void layer_part_integ(int n_profile, int ls_trunc, int ms, int n_red_eigensystem, double* cg_coeff_p, double* mu_p, double* eig_vec_p, double* theta_p, int isolir, double* i_direct_top_p, double* mu_0_p, double* uplm_sol_p, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* tau_p, double* sqs2_p, double* source_top_p, double* source_bottom_p, double* upm_c_p, int* k_sol_p, double* z_sol_p, double* q_0_p, double* q_1_p, int nd_profile, int nd_max_order, int nd_red_eigensystem) {
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  using rad_ccf::pi;
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, ((ls_trunc + 1) - ms));
  Fa<double, 2> mu(mu_p, 1, nd_profile, 1, nd_red_eigensystem);
  Fa<double, 3> eig_vec(eig_vec_p, 1, nd_profile, 1, (2 * nd_red_eigensystem), 1, nd_red_eigensystem);
  Fa<double, 2> theta(theta_p, 1, nd_profile, 1, nd_red_eigensystem);
  Fa<double, 1> i_direct_top(i_direct_top_p, 1, nd_profile);
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_profile, 1, ((ls_trunc + 2) - ms));
  Fa<double, 1> diff_planck(diff_planck_p, 1, nd_profile);
  Fa<double, 1> diff_planck_2(diff_planck_2_p, 1, nd_profile);
  Fa<double, 1> tau(tau_p, 1, nd_profile);
  Fa<double, 2> sqs2(sqs2_p, 1, nd_profile, 0, nd_max_order);
  Fa<double, 2> source_top(source_top_p, 1, nd_profile, 1, ((ls_trunc + 1) - ms));
  Fa<double, 2> source_bottom(source_bottom_p, 1, nd_profile, 1, ((ls_trunc + 1) - ms));
  Fa<double, 2> upm_c(upm_c_p, 1, nd_profile, 1, (2 * nd_red_eigensystem));
  Fa<int, 1> k_sol(k_sol_p, 1, nd_profile);
  Fa<double, 2> z_sol(z_sol_p, 1, nd_profile, 1, ((ls_trunc + 1) - ms));
  Fa<double, 1> q_0(q_0_p, 1, nd_profile);
  Fa<double, 1> q_1(q_1_p, 1, nd_profile);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "LAYER_PART_INTEG";
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> v_dif; v_dif.allocate(1, nd_profile, 1, ((ls_trunc + 2) - ms));
  [[maybe_unused]] Fal<double, 1> gamma; gamma.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> x; x.allocate(1, nd_profile);
  [[maybe_unused]] double m1ls = uninit_value<double>();
  [[maybe_unused]] Fal<double, 1> eig_sep; eig_sep.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> eig_sep_tmp; eig_sep_tmp.allocate(1, nd_profile);
  [[maybe_unused]] double eig_diff = uninit_value<double>();
  [[maybe_unused]] double const_ = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  {
    const auto _l8 = fview(upm_c);
    for (int _i2 = 1; _i2 <= _l8.ext[1]; ++_i2)
      for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
        _l8.at(_i1, _i2) = 0.0;
  }
  if ((isolir == ip_solar)) {
    { const int _e9 = n_profile;
    for (l = 1; l <= _e9; ++l) {
      k_sol(l) = 1;
      eig_sep(l) = std::abs((mu(l, 1) - mu_0(l)));
    } }
    { const int _e10 = n_red_eigensystem;
    for (k = 1; k <= _e10; ++k) {
      { const int _e11 = n_profile;
      for (l = 1; l <= _e11; ++l) {
        eig_sep_tmp(l) = std::abs((mu(l, k) - mu_0(l)));
        if ((eig_sep_tmp(l) < eig_sep(l))) {
          k_sol(l) = k;
          eig_sep(l) = eig_sep_tmp(l);
        }
      } }
    } }
    { const int _e12 = n_profile;
    for (l = 1; l <= _e12; ++l) {
      v_dif(l, 1) = 0.0e+00;
      m1ls = static_cast<double>((1 - (2 * (1 % 2))));
      v_dif(l, 2) = ((((-((mu_0(l) * sqs2(l, ms)) * v_dif(l, 1))) + ((sqs2(l, ms) * m1ls) * eig_vec(l, 1, k_sol(l))))) / cg_coeff(1));
    } }
    { const int _e13 = ((ls_trunc + 2) - ms);
    for (lsr = 3; lsr <= _e13; ++lsr) {
      { const int _e14 = n_profile;
      for (l = 1; l <= _e14; ++l) {
        m1ls = static_cast<double>((1 - (2 * ((lsr - 1) % 2))));
        v_dif(l, lsr) = (((((-((mu_0(l) * sqs2(l, ((lsr + ms) - 2))) * v_dif(l, (lsr - 1)))) - (cg_coeff((lsr - 2)) * v_dif(l, (lsr - 2)))) + ((sqs2(l, ((lsr + ms) - 2)) * m1ls) * eig_vec(l, (lsr - 1), k_sol(l))))) / cg_coeff((lsr - 1)));
      } }
    } }
    { const int _e15 = n_profile;
    for (l = 1; l <= _e15; ++l) {
      gamma(l) = (uplm_sol(l, ((ls_trunc + 2) - ms)) / v_dif(l, ((ls_trunc + 2) - ms)));
    } }
    { const int _e16 = ((ls_trunc + 1) - ms);
    for (lsr = 1; lsr <= _e16; ++lsr) {
      { const int _e17 = n_profile;
      for (l = 1; l <= _e17; ++l) {
        z_sol(l, lsr) = (i_direct_top(l) * (((gamma(l) * v_dif(l, lsr)) - uplm_sol(l, lsr))));
        source_top(l, lsr) = (i_direct_top(l) * (((gamma(l) * v_dif(l, lsr)) - uplm_sol(l, lsr))));
        if ((eig_sep(l) < 1.0e-06)) {
          eig_diff = (tau(l) / ((mu_0(l) * mu(l, k_sol(l)))));
          const_ = (-((gamma(l) * std::exp((-(tau(l) / mu_0(l))))) * ((eig_diff + ((0.5 * fipow(eig_diff, 2)) * ((mu(l, k_sol(l)) - mu_0(l))))))));
        } else {
          eig_diff = (tau(l) * (((1.0 / mu(l, k_sol(l))) - (1.0 / mu_0(l)))));
          if ((eig_diff < 0.0)) {
            const_ = (((gamma(l) * std::exp((-(tau(l) / mu(l, k_sol(l)))))) * ((std::exp(eig_diff) - 1.0))) / ((mu(l, k_sol(l)) - mu_0(l))));
          } else {
            const_ = (((gamma(l) * std::exp((-(tau(l) / mu_0(l))))) * ((1.0 - std::exp((-eig_diff))))) / ((mu(l, k_sol(l)) - mu_0(l))));
          }
        }
        m1ls = static_cast<double>((1 - (2 * ((lsr - 1) % 2))));
        source_bottom(l, lsr) = (((i_direct_top(l) * std::exp((-(tau(l) / mu_0(l))))) * (((gamma(l) * v_dif(l, lsr)) - uplm_sol(l, lsr)))) + (((i_direct_top(l) * eig_vec(l, lsr, k_sol(l))) * m1ls) * const_));
      } }
    } }
  } else if ((isolir == ip_infra_red)) {
    if ((ms == 0)) {
      { const int _e18 = n_profile;
      for (l = 1; l <= _e18; ++l) {
        q_0(l) = ((std::sqrt((4.0e+00 / ((3.0e+00 * pi)))) * diff_planck(l)) / (((sqs2(l, 1) * tau(l)) + std::numeric_limits<double>::epsilon())));
      } }
      if (l_ir_source_quad) {
        { const int _e19 = n_profile;
        for (l = 1; l <= _e19; ++l) {
          q_1(l) = (((2.0e+00 * std::sqrt((4.0e+00 / ((3.0e+00 * pi))))) * diff_planck_2(l)) / (((sqs2(l, 1) * fipow(tau(l), 2)) + std::numeric_limits<double>::epsilon())));
          source_top(l, 1) = ((cg_coeff(1) * q_1(l)) / sqs2(l, 0));
          source_bottom(l, 1) = source_top(l, 1);
          source_top(l, 2) = (q_0(l) - (0.5e+00 * q_1(l)));
          source_bottom(l, 2) = (q_0(l) + (0.5e+00 * q_1(l)));
        } }
        if ((ls_trunc > 1)) {
          { const int _e20 = n_profile;
          for (l = 1; l <= _e20; ++l) {
            source_top(l, 3) = ((cg_coeff(2) * q_1(l)) / sqs2(l, 2));
            source_bottom(l, 3) = source_top(l, 3);
          } }
        }
      } else {
        { const int _e21 = n_profile;
        for (l = 1; l <= _e21; ++l) {
          source_top(l, 1) = 0.0e+00;
          source_bottom(l, 1) = 0.0e+00;
          source_top(l, 2) = q_0(l);
          source_bottom(l, 2) = source_top(l, 2);
        } }
        if ((ls_trunc > 1)) {
          { const int _e22 = n_profile;
          for (l = 1; l <= _e22; ++l) {
            source_top(l, 3) = 0.0e+00;
            source_bottom(l, 3) = 0.0e+00;
          } }
        }
      }
      { const int _e23 = ((ls_trunc + 1) - ms);
      for (lsr = 4; lsr <= _e23; ++lsr) {
        { const int _e24 = n_profile;
        for (l = 1; l <= _e24; ++l) {
          source_top(l, lsr) = 0.0e+00;
          source_bottom(l, lsr) = 0.0e+00;
        } }
      } }
      { const int _e25 = n_red_eigensystem;
      for (k = 1; k <= _e25; ++k) {
        { const int _e26 = n_profile;
        for (l = 1; l <= _e26; ++l) {
          upm_c(l, (k + n_red_eigensystem)) = (-((q_0(l) * sqs2(l, 1)) * eig_vec(l, 2, k)));
          upm_c(l, k) = (-upm_c(l, (k + n_red_eigensystem)));
        } }
      } }
      { const int _e27 = ((ls_trunc + 1) - ms);
      for (lsr = 1; lsr <= _e27; ++lsr) {
        m1ls = static_cast<double>((1 - (2 * ((lsr - 1) % 2))));
        { const int _e28 = n_profile;
        for (l = 1; l <= _e28; ++l) {
          x(l) = ((upm_c(l, (1 + n_red_eigensystem)) * ((theta(l, 1) - m1ls))) * eig_vec(l, lsr, 1));
        } }
        { const int _e29 = n_red_eigensystem;
        for (k = 2; k <= _e29; ++k) {
          { const int _e30 = n_profile;
          for (l = 1; l <= _e30; ++l) {
            x(l) = (x(l) + ((upm_c(l, (k + n_red_eigensystem)) * ((theta(l, k) - m1ls))) * eig_vec(l, lsr, k)));
          } }
        } }
        { const int _e31 = n_profile;
        for (l = 1; l <= _e31; ++l) {
          source_top(l, lsr) = (source_top(l, lsr) + x(l));
          source_bottom(l, lsr) = (source_bottom(l, lsr) - (m1ls * x(l)));
        } }
      } }
    } else {
      { const int _e32 = ((ls_trunc + 1) - ms);
      for (lsr = 1; lsr <= _e32; ++lsr) {
        { const int _e33 = n_profile;
        for (l = 1; l <= _e33; ++l) {
          source_top(l, lsr) = 0.0e+00;
          source_bottom(l, lsr) = 0.0e+00;
        } }
      } }
    }
  }
}

}  // namespace lfric::physics
