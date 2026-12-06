// set_level_weights (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_level_weights.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"

namespace lfric::physics {

// set_level_weights (set_level_weights.f90 lines 34-316)
void set_level_weights(int i, int n_profile, int ls_trunc, int ms, int n_red_eigensystem, double* cg_coeff_p, double* mu_p, double* eig_vec_p, int isolir, double* z_sol_p, double* mu_0_p, double* q_0_p, lg l_ir_source_quad, double* q_1_p, double* upm_c_p, int* k_sol_p, double* tau_p, double* sqs2_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, lg& l_assign, int& i_assign_level, double* c_ylm_p, double* weight_u_p, int nd_profile, int nd_viewing_level, int nd_max_order, int nd_red_eigensystem, int nd_sph_cf_weight) {
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, ((ls_trunc + 1) - ms));
  Fa<double, 2> mu(mu_p, 1, nd_profile, 1, nd_red_eigensystem);
  Fa<double, 3> eig_vec(eig_vec_p, 1, nd_profile, 1, (2 * nd_red_eigensystem), 1, nd_red_eigensystem);
  Fa<double, 2> z_sol(z_sol_p, 1, nd_profile, 1, ((ls_trunc + 1) - ms));
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 1> q_0(q_0_p, 1, nd_profile);
  Fa<double, 1> q_1(q_1_p, 1, nd_profile);
  Fa<double, 2> upm_c(upm_c_p, 1, nd_profile, 1, (2 * nd_red_eigensystem));
  Fa<int, 1> k_sol(k_sol_p, 1, nd_profile);
  Fa<double, 1> tau(tau_p, 1, nd_profile);
  Fa<double, 2> sqs2(sqs2_p, 1, nd_profile, 0, nd_max_order);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 3> c_ylm(c_ylm_p, 1, nd_profile, 1, nd_viewing_level, 1, ((ls_trunc + 1) - ms));
  Fa<double, 4> weight_u(weight_u_p, 1, nd_profile, 1, nd_viewing_level, 1, nd_sph_cf_weight, 1, (2 * nd_red_eigensystem));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_LEVEL_WEIGHTS";
  [[maybe_unused]] int ivm = uninit_value<int>();
  [[maybe_unused]] int ivp = uninit_value<int>();
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double m1ls = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> exp_minus; exp_minus.allocate(1, nd_profile, 1, nd_red_eigensystem);
  [[maybe_unused]] Fal<double, 2> exp_plus; exp_plus.allocate(1, nd_profile, 1, nd_red_eigensystem);
  [[maybe_unused]] Fal<double, 1> x_m; x_m.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> x_p; x_p.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { while (l_assign) {
    { const int _e1 = n_red_eigensystem;
    for (k = 1; k <= _e1; ++k) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        exp_minus(l, k) = std::exp((-((frac_rad_layer(i_assign_level) * tau(l)) / mu(l, k))));
        exp_plus(l, k) = std::exp(((((frac_rad_layer(i_assign_level) - 1.0e+00)) * tau(l)) / mu(l, k)));
      } }
    } }
    if ((isolir == ip_solar)) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        x_m(l) = std::exp((-((frac_rad_layer(i_assign_level) * tau(l)) / mu_0(l))));
      } }
      { const int _e4 = ((ls_trunc - ms) + 1);
      for (lsr = 1; lsr <= _e4; ++lsr) {
        { const int _e5 = n_profile;
        for (l = 1; l <= _e5; ++l) {
          c_ylm(l, i_assign_level, lsr) = (c_ylm(l, i_assign_level, lsr) + (x_m(l) * z_sol(l, lsr)));
        } }
      } }
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        x_m(l) = (upm_c(l, k_sol(l)) * exp_minus(l, k_sol(l)));
      } }
      { const int _e7 = ((ls_trunc - ms) + 1);
      for (lsr = 1; lsr <= _e7; ++lsr) {
        m1ls = static_cast<double>((1 - (2 * (((lsr - 1)) % 2))));
        { const int _e8 = n_profile;
        for (l = 1; l <= _e8; ++l) {
          c_ylm(l, i_assign_level, lsr) = (c_ylm(l, i_assign_level, lsr) + ((x_m(l) * m1ls) * eig_vec(l, lsr, k_sol(l))));
        } }
      } }
    } else if ((isolir == ip_infra_red)) {
      if ((ms == 0)) {
        if (l_ir_source_quad) {
          { const int _e9 = n_profile;
          for (l = 1; l <= _e9; ++l) {
            c_ylm(l, i_assign_level, 1) = (c_ylm(l, i_assign_level, 1) + ((cg_coeff(1) * q_1(l)) / sqs2(l, 0)));
            c_ylm(l, i_assign_level, 2) = ((c_ylm(l, i_assign_level, 2) + q_0(l)) + (q_1(l) * ((frac_rad_layer(i_assign_level) - 0.5e+00))));
          } }
          if ((ls_trunc > 1)) {
            { const int _e10 = n_profile;
            for (l = 1; l <= _e10; ++l) {
              c_ylm(l, i_assign_level, 3) = (((c_ylm(l, i_assign_level, 3) * cg_coeff(2)) * q_1(l)) / sqs2(l, 2));
            } }
          }
        } else {
          { const int _e11 = n_profile;
          for (l = 1; l <= _e11; ++l) {
            c_ylm(l, i_assign_level, 2) = (c_ylm(l, i_assign_level, 2) + q_0(l));
          } }
          { const int _e12 = n_red_eigensystem;
          for (k = 1; k <= _e12; ++k) {
            { const int _e13 = n_profile;
            for (l = 1; l <= _e13; ++l) {
              x_m(l) = (upm_c(l, k) * exp_minus(l, k));
              x_p(l) = (upm_c(l, (k + n_red_eigensystem)) * exp_plus(l, k));
            } }
            { const int _e14 = ((ls_trunc + 1) - ms);
            for (lsr = 1; lsr <= _e14; ++lsr) {
              m1ls = static_cast<double>((1 - (2 * ((lsr - 1) % 2))));
              { const int _e15 = n_profile;
              for (l = 1; l <= _e15; ++l) {
                c_ylm(l, i_assign_level, lsr) = (c_ylm(l, i_assign_level, lsr) + ((((x_m(l) * m1ls) + x_p(l))) * eig_vec(l, lsr, k)));
              } }
            } }
          } }
        }
      }
    }
    { const int _e16 = n_red_eigensystem;
    for (k = 1; k <= _e16; ++k) {
      ivm = k;
      ivp = (ivm + n_red_eigensystem);
      { const int _e17 = ((ls_trunc + 1) - ms);
      for (lsr = 1; lsr <= _e17; ++lsr) {
        m1ls = static_cast<double>((1 - (2 * (((lsr - 1)) % 2))));
        { const int _e18 = n_profile;
        for (l = 1; l <= _e18; ++l) {
          weight_u(l, i_assign_level, lsr, ivm) = ((eig_vec(l, lsr, k) * exp_minus(l, k)) * m1ls);
          weight_u(l, i_assign_level, lsr, ivp) = (eig_vec(l, lsr, k) * exp_plus(l, k));
        } }
      } }
    } }
    i_assign_level = (i_assign_level + 1);
    if ((i_assign_level <= n_viewing_level)) {
      if ((i_rad_layer(i_assign_level) > i)) l_assign = false;
    } else {
      l_assign = false;
    }
  } }
}

}  // namespace lfric::physics
