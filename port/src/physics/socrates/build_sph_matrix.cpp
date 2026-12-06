// build_sph_matrix (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/build_sph_matrix.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/eig_sys.hpp"
#include "physics/socrates/layer_part_integ.hpp"
#include "physics/socrates/set_level_weights.hpp"
#include "physics/socrates/set_dirn_weights.hpp"
#include "physics/socrates/calc_surf_rad.hpp"
#include "physics/socrates/calc_top_rad.hpp"

namespace lfric::physics {

// build_sph_matrix (build_sph_matrix.f90 lines 64-957)
void build_sph_matrix(int i_sph_algorithm, double euler_factor, int n_profile, int n_layer, int ls_trunc, int ms, int n_red_eigensystem, double* cg_coeff_p, double* kappa_p, double* up_lm_p, int isolir, double* i_direct_p, double* mu_0_p, double* uplm_sol_p, double* azim_factor_p, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_down_inc_p, double* tau_p, double* omega_p, double* phase_fnc_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, double* cgk_p, double* d_planck_flux_surface_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* mu_v_p, double* a_p, double* b_p, double* c_ylm_p, double* weight_u_p, double* radiance_p, int nd_profile, int nd_radiance_profile, int nd_layer, int nd_viewing_level, int nd_direction, int nd_max_order, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_red_eigensystem, int nd_sph_equation, int nd_sph_diagonal, int nd_sph_cf_weight, int nd_sph_u_range) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_sph_direct;
  using rad_pcf::ip_sph_reduced_iter;
  using rad_ccf::pi;
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, ((ls_trunc + 1) - ms));
  Fa<double, 2> kappa(kappa_p, 1, (nd_max_order / 2), 1, (nd_max_order / 2));
  Fa<double, 3> up_lm(up_lm_p, 1, nd_profile, 1, (nd_max_order + 1), 1, nd_direction);
  Fa<double, 2> i_direct(i_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_profile, 1, ((ls_trunc + 2) - ms));
  Fa<double, 2> azim_factor(azim_factor_p, 1, nd_profile, 1, nd_direction);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> flux_down_inc(flux_down_inc_p, 1, nd_profile);
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> omega(omega_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> phase_fnc(phase_fnc_p, 1, nd_profile, 1, nd_layer, 1, nd_max_order);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, nd_brdf_basis_fnc);
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 3> brdf_sol(brdf_sol_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 3> brdf_hemi(brdf_hemi_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 2> cgk(cgk_p, 1, ((nd_brdf_trunc / 2) + 1), 1, nd_max_order);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 2> mu_v(mu_v_p, 1, nd_profile, 1, nd_direction);
  Fa<double, 3> a(a_p, 1, nd_profile, 1, nd_sph_equation, 1, nd_sph_diagonal);
  Fa<double, 2> b(b_p, 1, nd_profile, 1, nd_sph_equation);
  Fa<double, 3> c_ylm(c_ylm_p, 1, nd_profile, 1, nd_viewing_level, 1, ((ls_trunc + 1) - ms));
  Fa<double, 4> weight_u(weight_u_p, 1, nd_profile, 1, nd_viewing_level, 1, nd_sph_cf_weight, 1, nd_sph_u_range);
  Fa<double, 3> radiance(radiance_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "BUILD_SPH_MATRIX";
  [[maybe_unused]] int ie = uninit_value<int>();
  [[maybe_unused]] int ivma = uninit_value<int>();
  [[maybe_unused]] int ivmb = uninit_value<int>();
  [[maybe_unused]] int ivpa = uninit_value<int>();
  [[maybe_unused]] int ivpb = uninit_value<int>();
  [[maybe_unused]] int i_above = uninit_value<int>();
  [[maybe_unused]] int i_below = uninit_value<int>();
  [[maybe_unused]] int i_assign_level = uninit_value<int>();
  [[maybe_unused]] int ls_p = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int lsr_p = uninit_value<int>();
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] int ls_d = uninit_value<int>();
  [[maybe_unused]] int lsr_d = uninit_value<int>();
  [[maybe_unused]] int ls_dd = uninit_value<int>();
  [[maybe_unused]] int lsr_dd = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] lg l_assign = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] Fal<double, 2> ss; ss.allocate(1, nd_profile, 0, nd_max_order);
  [[maybe_unused]] Fal<double, 2> ssrt; ssrt.allocate(1, nd_profile, 0, nd_max_order);
  [[maybe_unused]] Fal<double, 3> mu; mu.allocate(1, nd_profile, 1, nd_red_eigensystem, 1, 2);
  [[maybe_unused]] Fal<double, 4> eig_vec; eig_vec.allocate(1, nd_profile, 1, (2 * nd_red_eigensystem), 1, nd_red_eigensystem, 1, 2);
  [[maybe_unused]] Fal<double, 3> theta; theta.allocate(1, nd_profile, 1, nd_red_eigensystem, 1, 2);
  [[maybe_unused]] Fal<double, 3> source_top; source_top.allocate(1, nd_profile, 1, ((ls_trunc + 1) - ms), 1, 2);
  [[maybe_unused]] Fal<double, 3> source_bottom; source_bottom.allocate(1, nd_profile, 1, ((ls_trunc + 1) - ms), 1, 2);
  [[maybe_unused]] Fal<double, 2> surface_term; surface_term.allocate(1, nd_profile, 1, ((ls_trunc + 1) - ms));
  [[maybe_unused]] Fal<double, 1> b_factor; b_factor.allocate(1, nd_profile);
  [[maybe_unused]] double ksi = uninit_value<double>();
  [[maybe_unused]] double phi = uninit_value<double>();
  [[maybe_unused]] double phi_d = uninit_value<double>();
  [[maybe_unused]] double lambda = uninit_value<double>();
  [[maybe_unused]] double lambda_d = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> z_sol; z_sol.allocate(1, nd_profile, 1, ((ls_trunc + 1) - ms));
  [[maybe_unused]] Fal<double, 1> q_0; q_0.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> q_1; q_1.allocate(1, nd_profile);
  [[maybe_unused]] Fal<int, 1> k_sol; k_sol.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> upm_c; upm_c.allocate(1, nd_profile, 1, (2 * nd_red_eigensystem));
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ((2 * n_layer) * n_red_eigensystem);
  for (ie = 1; ie <= _e1; ++ie) {
    { const int _e2 = (6 * n_red_eigensystem);
    for (k = 1; k <= _e2; ++k) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        a(l, ie, k) = 0.0e+00;
      } }
    } }
  } }
  i_assign_level = 1;
  i_below = 1;
  if ((ms == 0)) {
    { const int _e4 = n_profile;
    for (l = 1; l <= _e4; ++l) {
      ss(l, ms) = (1.0e+00 - omega(l, 1));
      ssrt(l, ms) = std::sqrt(ss(l, ms));
    } }
  }
  { const int _e5 = ls_trunc;
  for (ls = std::max<int>(1, ms); ls <= _e5; ++ls) {
    { const int _e6 = n_profile;
    for (l = 1; l <= _e6; ++l) {
      ss(l, ls) = (1.0e+00 - (omega(l, 1) * phase_fnc(l, 1, ls)));
      ssrt(l, ls) = std::sqrt(ss(l, ls));
    } }
  } }
  eig_sys(n_profile, ls_trunc, ms, n_red_eigensystem, cg_coeff.p, &ssrt(1, 0), &mu(1, 1, i_below), &eig_vec(1, 1, 1, i_below), nd_profile, nd_red_eigensystem, nd_max_order);
  { const int _e7 = n_red_eigensystem;
  for (k = 1; k <= _e7; ++k) {
    { const int _e8 = n_profile;
    for (l = 1; l <= _e8; ++l) {
      theta(l, k, i_below) = std::exp((-(tau(l, 1) / mu(l, k, i_below))));
    } }
  } }
  layer_part_integ(n_profile, ls_trunc, ms, n_red_eigensystem, cg_coeff.p, &mu(1, 1, i_below), &eig_vec(1, 1, 1, i_below), &theta(1, 1, i_below), isolir, &i_direct(1, 0), mu_0.p, uplm_sol.p, &diff_planck(1, 1), l_ir_source_quad, &diff_planck_2(1, 1), &tau(1, 1), &ss(1, 0), &source_top(1, 1, i_below), &source_bottom(1, 1, i_below), upm_c.p, k_sol.p, z_sol.p, q_0.p, q_1.p, nd_profile, nd_max_order, nd_red_eigensystem);
  { const int _e9 = ((ls_trunc + 1) - ms); const int _s10 = 2;
  for (lsr_p = 2; _s10 > 0 ? lsr_p <= _e9 : lsr_p >= _e9; lsr_p += _s10) {
    ie = (lsr_p / 2);
    { const int _e11 = n_profile;
    for (l = 1; l <= _e11; ++l) {
      b(l, ie) = (-(0.5e+00 * source_top(l, lsr_p, i_below)));
    } }
    if ((ms == 0)) {
      { const int _e12 = n_profile;
      for (l = 1; l <= _e12; ++l) {
        b(l, ie) = (b(l, ie) + (kappa((lsr_p / 2), 1) * ((((2.0e+00 * flux_down_inc(l)) / std::sqrt(pi)) - source_top(l, 1, i_below)))));
      } }
    }
    { const int _e13 = (ls_trunc - ms); const int _s14 = 2;
    for (lsr = std::max<int>((3 - (2 * ms)), 1); _s14 > 0 ? lsr <= _e13 : lsr >= _e13; lsr += _s14) {
      { const int _e15 = n_profile;
      for (l = 1; l <= _e15; ++l) {
        b(l, ie) = (b(l, ie) - (kappa((lsr_p / 2), (((lsr + 1)) / 2)) * source_top(l, lsr, i_below)));
      } }
    } }
    { const int _e16 = n_red_eigensystem;
    for (k = 1; k <= _e16; ++k) {
      ivmb = (k + (2 * n_red_eigensystem));
      ivpb = (ivmb + n_red_eigensystem);
      { const int _e17 = n_profile;
      for (l = 1; l <= _e17; ++l) {
        a(l, ie, ivpb) = (0.5e+00 * eig_vec(l, lsr_p, k, i_below));
      } }
      { const int _e18 = (ls_trunc - 1); const int _s19 = 2;
      for (ls = ms; _s19 > 0 ? ls <= _e18 : ls >= _e18; ls += _s19) {
        lsr = ((ls + 1) - ms);
        { const int _e20 = n_profile;
        for (l = 1; l <= _e20; ++l) {
          a(l, ie, ivpb) = (a(l, ie, ivpb) + (kappa((lsr_p / 2), (((lsr + 1)) / 2)) * eig_vec(l, lsr, k, i_below)));
        } }
      } }
      { const int _e21 = n_profile;
      for (l = 1; l <= _e21; ++l) {
        a(l, ie, ivmb) = (a(l, ie, ivpb) - eig_vec(l, lsr_p, k, i_below));
        a(l, ie, ivpb) = (a(l, ie, ivpb) * theta(l, k, i_below));
      } }
    } }
  } }
  if ((i_sph_algorithm == ip_sph_direct)) {
    l_assign = ((i_assign_level <= n_viewing_level));
    if (l_assign) l_assign = ((i_rad_layer(i_assign_level) == 1));
    set_level_weights(1, n_profile, ls_trunc, ms, n_red_eigensystem, cg_coeff.p, &mu(1, 1, i_below), &eig_vec(1, 1, 1, i_below), isolir, &z_sol(1, 1), mu_0.p, q_0.p, l_ir_source_quad, q_1.p, upm_c.p, k_sol.p, tau.p, ss.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, l_assign, i_assign_level, c_ylm.p, &weight_u(1, 1, 1, 1), nd_profile, nd_viewing_level, nd_max_order, nd_red_eigensystem, nd_sph_cf_weight);
  } else if ((i_sph_algorithm == ip_sph_reduced_iter)) {
    set_dirn_weights(n_profile, ms, ls_trunc, up_lm.p, n_direction, mu_v.p, azim_factor.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, 1, n_red_eigensystem, &mu(1, 1, i_below), &eig_vec(1, 1, 1, i_below), isolir, &z_sol(1, 1), mu_0.p, l_ir_source_quad, diff_planck.p, upm_c.p, k_sol.p, tau.p, omega.p, phase_fnc.p, &weight_u(1, 1, 1, 1), radiance.p, nd_profile, nd_layer, nd_direction, nd_viewing_level, nd_red_eigensystem, nd_max_order);
  }
  { const int _e22 = n_layer;
  for (i = 2; i <= _e22; ++i) {
    i_above = i_below;
    i_below = (3 - i_below);
    if ((ms == 0)) {
      { const int _e23 = n_profile;
      for (l = 1; l <= _e23; ++l) {
        ss(l, ms) = (1.0e+00 - omega(l, i));
        ssrt(l, ms) = std::sqrt(ss(l, ms));
      } }
    }
    { const int _e24 = ls_trunc;
    for (ls = std::max<int>(1, ms); ls <= _e24; ++ls) {
      { const int _e25 = n_profile;
      for (l = 1; l <= _e25; ++l) {
        ss(l, ls) = (1.0e+00 - (omega(l, i) * phase_fnc(l, i, ls)));
        ssrt(l, ls) = std::sqrt(ss(l, ls));
      } }
    } }
    eig_sys(n_profile, ls_trunc, ms, n_red_eigensystem, cg_coeff.p, &ssrt(1, 0), &mu(1, 1, i_below), &eig_vec(1, 1, 1, i_below), nd_profile, nd_red_eigensystem, nd_max_order);
    { const int _e26 = n_red_eigensystem;
    for (k = 1; k <= _e26; ++k) {
      { const int _e27 = n_profile;
      for (l = 1; l <= _e27; ++l) {
        theta(l, k, i_below) = std::exp((-(tau(l, i) / mu(l, k, i_below))));
      } }
    } }
    layer_part_integ(n_profile, ls_trunc, ms, n_red_eigensystem, cg_coeff.p, &mu(1, 1, i_below), &eig_vec(1, 1, 1, i_below), &theta(1, 1, i_below), isolir, &i_direct(1, (i - 1)), mu_0.p, uplm_sol.p, &diff_planck(1, i), l_ir_source_quad, &diff_planck_2(1, i), &tau(1, i), &ss(1, 0), &source_top(1, 1, i_below), &source_bottom(1, 1, i_below), upm_c.p, k_sol.p, z_sol.p, q_0.p, q_1.p, nd_profile, nd_max_order, nd_red_eigensystem);
    { const int _e28 = (2 * n_red_eigensystem);
    for (lsr = 1; lsr <= _e28; ++lsr) {
      if (((lsr % 2) == 1)) {
        ie = ((n_red_eigensystem * (((2 * i) - 3))) + (((lsr + 1)) / 2));
      } else if (((lsr % 2) == 0)) {
        ie = ((n_red_eigensystem * (((2 * i) - 2))) + (lsr / 2));
      }
      { const int _e29 = n_red_eigensystem;
      for (k = 1; k <= _e29; ++k) {
        ivma = k;
        ivpa = (ivma + n_red_eigensystem);
        ivmb = (ivpa + n_red_eigensystem);
        ivpb = (ivmb + n_red_eigensystem);
        { const int _e30 = n_profile;
        for (l = 1; l <= _e30; ++l) {
          a(l, ie, ivma) = ((eig_vec(l, lsr, k, i_above) * theta(l, k, i_above)) * static_cast<double>((1 - (2 * ((lsr - 1) % 2)))));
          a(l, ie, ivpa) = eig_vec(l, lsr, k, i_above);
          a(l, ie, ivmb) = (-(eig_vec(l, lsr, k, i_below) * static_cast<double>((1 - (2 * ((lsr - 1) % 2))))));
          a(l, ie, ivpb) = (-(eig_vec(l, lsr, k, i_below) * theta(l, k, i_below)));
        } }
      } }
      { const int _e31 = n_profile;
      for (l = 1; l <= _e31; ++l) {
        b(l, ie) = (source_top(l, lsr, i_below) - source_bottom(l, lsr, i_above));
      } }
    } }
    if ((i_sph_algorithm == ip_sph_direct)) {
      l_assign = ((i_assign_level <= n_viewing_level));
      if (l_assign) l_assign = ((i_rad_layer(i_assign_level) == i));
      set_level_weights(i, n_profile, ls_trunc, ms, n_red_eigensystem, cg_coeff.p, &mu(1, 1, i_below), &eig_vec(1, 1, 1, i_below), isolir, &z_sol(1, 1), mu_0.p, q_0.p, l_ir_source_quad, q_1.p, upm_c.p, k_sol.p, &tau(1, i), ss.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, l_assign, i_assign_level, c_ylm.p, &weight_u(1, 1, 1, 1), nd_profile, nd_viewing_level, nd_max_order, nd_red_eigensystem, nd_sph_cf_weight);
    } else if ((i_sph_algorithm == ip_sph_reduced_iter)) {
      set_dirn_weights(n_profile, ms, ls_trunc, up_lm.p, n_direction, mu_v.p, azim_factor.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, i, n_red_eigensystem, &mu(1, 1, i_below), &eig_vec(1, 1, 1, i_below), isolir, &z_sol(1, 1), mu_0.p, l_ir_source_quad, diff_planck.p, upm_c.p, k_sol.p, tau.p, omega.p, phase_fnc.p, &weight_u(1, 1, 1, (1 + ((2 * n_red_eigensystem) * ((i - 1))))), radiance.p, nd_profile, nd_layer, nd_direction, nd_viewing_level, nd_red_eigensystem, nd_max_order);
    }
  } }
  i_above = i_below;
  { const int _e32 = ((ls_trunc + 1) - ms); const int _s33 = 2;
  for (lsr_p = 2; _s33 > 0 ? lsr_p <= _e32 : lsr_p >= _e32; lsr_p += _s33) {
    ls_p = ((lsr_p + ms) - 1);
    ie = ((n_red_eigensystem * (((2 * n_layer) - 1))) + (lsr_p / 2));
    { const int _e34 = n_profile;
    for (l = 1; l <= _e34; ++l) {
      b(l, ie) = 0.0e+00;
    } }
    { const int _e35 = n_profile;
    for (l = 1; l <= _e35; ++l) {
      b(l, ie) = (b(l, ie) - ((static_cast<double>((1 - (2 * (ls_p % 2)))) * 0.5e+00) * source_bottom(l, lsr_p, i_above)));
    } }
    if (((((isolir == ip_infra_red)) && ((ms == 0))) && ((lsr_p == 1)))) {
      { const int _e36 = n_profile;
      for (l = 1; l <= _e36; ++l) {
        b(l, ie) = (b(l, ie) + (d_planck_flux_surface(l) / std::sqrt(pi)));
      } }
    }
    { const int _e37 = (ls_trunc - ms); const int _s38 = 2;
    for (lsr = 1; _s38 > 0 ? lsr <= _e37 : lsr >= _e37; lsr += _s38) {
      { const int _e39 = n_profile;
      for (l = 1; l <= _e39; ++l) {
        b(l, ie) = (b(l, ie) - ((static_cast<double>((1 - (2 * (((lsr + ms) - 1) % 2)))) * kappa((lsr_p / 2), (((lsr + 1)) / 2))) * source_bottom(l, lsr, i_above)));
      } }
      if (((((isolir == ip_infra_red)) && ((ms == 0))) && ((lsr == 1)))) {
        { const int _e40 = n_profile;
        for (l = 1; l <= _e40; ++l) {
          b(l, ie) = (b(l, ie) + (((kappa((lsr_p / 2), (((lsr + 1)) / 2)) * d_planck_flux_surface(l)) * 2.0e+00) / std::sqrt(pi)));
        } }
      }
    } }
    { const int _e41 = n_red_eigensystem;
    for (k = 1; k <= _e41; ++k) {
      ivma = k;
      ivpa = (ivma + n_red_eigensystem);
      ls_p = ((lsr_p + ms) - 1);
      { const int _e42 = n_profile;
      for (l = 1; l <= _e42; ++l) {
        a(l, ie, ivpa) = (a(l, ie, ivpa) + ((static_cast<double>((1 - (2 * (ls_p % 2)))) * 0.5e+00) * eig_vec(l, lsr_p, k, i_above)));
      } }
      { const int _e43 = (ls_trunc - 1); const int _s44 = 2;
      for (ls = ms; _s44 > 0 ? ls <= _e43 : ls >= _e43; ls += _s44) {
        lsr = ((ls + 1) - ms);
        { const int _e45 = n_profile;
        for (l = 1; l <= _e45; ++l) {
          a(l, ie, ivpa) = (a(l, ie, ivpa) + ((static_cast<double>((1 - (2 * (ls % 2)))) * kappa((lsr_p / 2), (((lsr + 1)) / 2))) * eig_vec(l, lsr, k, i_above)));
        } }
      } }
      { const int _e46 = n_profile;
      for (l = 1; l <= _e46; ++l) {
        a(l, ie, ivma) = (a(l, ie, ivpa) + (static_cast<double>((1 - (2 * (ms % 2)))) * eig_vec(l, lsr_p, k, i_above)));
      } }
    } }
    if ((ms <= ls_brdf_trunc)) {
      if ((isolir == ip_solar)) {
        { const int _e47 = n_brdf_basis_fnc;
        for (j = 1; j <= _e47; ++j) {
          { const int _e48 = n_profile;
          for (l = 1; l <= _e48; ++l) {
            b_factor(l) = 0.0e+00;
          } }
          { const int _e49 = (ls_brdf_trunc - (ms % 2)); const int _s50 = 2;
          for (ls = ms; _s50 > 0 ? ls <= _e49 : ls >= _e49; ls += _s50) {
            lsr = ((ls + 1) - ms);
            ksi = (kappa((lsr_p / 2), 1) * f_brdf(j, 0, (ls / 2), ms));
            { const int _e51 = (ls_brdf_trunc - (ms % 2)); const int _s52 = 2;
            for (ls_d = (ms + 2); _s52 > 0 ? ls_d <= _e51 : ls_d >= _e51; ls_d += _s52) {
              lsr_d = ((ls_d - ms) + 1);
              ksi = (ksi + (kappa((lsr_p / 2), (((lsr_d + 1)) / 2)) * f_brdf(j, (ls_d / 2), (ls / 2), ms)));
            } }
            { const int _e53 = n_profile;
            for (l = 1; l <= _e53; ++l) {
              b_factor(l) = (b_factor(l) + (ksi * uplm_sol(l, lsr)));
            } }
          } }
          { const int _e54 = n_profile;
          for (l = 1; l <= _e54; ++l) {
            b(l, ie) = (b(l, ie) + ((((i_direct(l, n_layer) * mu_0(l)) * static_cast<double>((1 - (2 * (ms % 2))))) * rho_alb(l, j)) * b_factor(l)));
          } }
        } }
      } else if ((isolir == ip_infra_red)) {
        if ((ms == 0)) {
          { const int _e55 = n_brdf_basis_fnc;
          for (j = 1; j <= _e55; ++j) {
            lambda = 0.0e+00;
            { const int _e56 = ls_brdf_trunc; const int _s57 = 2;
            for (ls_d = 0; _s57 > 0 ? ls_d <= _e56 : ls_d >= _e56; ls_d += _s57) {
              lsr_d = (ls_d + 1);
              lambda_d = 0.0e+00;
              { const int _e58 = ls_brdf_trunc; const int _s59 = 2;
              for (ls_dd = 0; _s59 > 0 ? ls_dd <= _e58 : ls_dd >= _e58; ls_dd += _s59) {
                lsr_dd = (ls_dd + 1);
                lambda_d = (lambda_d + (kappa((lsr_p / 2), (((lsr_dd + 1)) / 2)) * f_brdf(j, (ls_dd / 2), (ls_d / 2), ms)));
              } }
              lambda = (lambda + (kappa(1, (((lsr_d + 1)) / 2)) * lambda_d));
            } }
            { const int _e60 = n_profile;
            for (l = 1; l <= _e60; ++l) {
              b(l, ie) = (b(l, ie) + ((((rho_alb(l, j) * lambda) * std::sqrt(((4.0e+00 * pi) / 3.0e+00))) * d_planck_flux_surface(l)) / pi));
            } }
          } }
        }
      }
      { const int _e61 = ls_trunc;
      for (ls = ms; ls <= _e61; ++ls) {
        lsr = ((ls + 1) - ms);
        { const int _e62 = n_profile;
        for (l = 1; l <= _e62; ++l) {
          surface_term(l, lsr) = 0.0e+00;
        } }
        { const int _e63 = n_brdf_basis_fnc;
        for (j = 1; j <= _e63; ++j) {
          phi = 0.0e+00;
          { const int _e64 = (ls_brdf_trunc - (ms % 2)); const int _s65 = 2;
          for (ls_d = ms; _s65 > 0 ? ls_d <= _e64 : ls_d >= _e64; ls_d += _s65) {
            lsr_d = ((ls_d - ms) + 1);
            phi_d = 0.0e+00;
            { const int _e66 = (ls_brdf_trunc - (ms % 2)); const int _s67 = 2;
            for (ls_dd = ms; _s67 > 0 ? ls_dd <= _e66 : ls_dd >= _e66; ls_dd += _s67) {
              lsr_dd = ((ls_dd - ms) + 1);
              phi_d = (phi_d + (cgk((((lsr_dd + 1)) / 2), lsr) * f_brdf(j, (ls_d / 2), (ls_dd / 2), ms)));
            } }
            phi = (phi + (kappa((lsr_p / 2), (((lsr_d + 1)) / 2)) * phi_d));
          } }
          { const int _e68 = n_profile;
          for (l = 1; l <= _e68; ++l) {
            surface_term(l, lsr) = (surface_term(l, lsr) + ((rho_alb(l, j) * phi) * static_cast<double>((1 - (2 * (ms % 2))))));
          } }
        } }
        { const int _e69 = n_profile;
        for (l = 1; l <= _e69; ++l) {
          b(l, ie) = (b(l, ie) - (source_bottom(l, lsr, i_above) * surface_term(l, lsr)));
        } }
        { const int _e70 = n_red_eigensystem;
        for (k = 1; k <= _e70; ++k) {
          ivma = k;
          ivpa = (ivma + n_red_eigensystem);
          { const int _e71 = n_profile;
          for (l = 1; l <= _e71; ++l) {
            a(l, ie, ivma) = (a(l, ie, ivma) + ((surface_term(l, lsr) * static_cast<double>((1 - (2 * ((lsr - 1) % 2))))) * eig_vec(l, lsr, k, i_above)));
            a(l, ie, ivpa) = (a(l, ie, ivpa) + (surface_term(l, lsr) * eig_vec(l, lsr, k, i_above)));
          } }
        } }
      } }
    }
    { const int _e72 = n_red_eigensystem;
    for (k = 1; k <= _e72; ++k) {
      ivma = k;
      { const int _e73 = n_profile;
      for (l = 1; l <= _e73; ++l) {
        a(l, ie, ivma) = (a(l, ie, ivma) * theta(l, k, i_above));
      } }
    } }
  } }
  if ((i_sph_algorithm == ip_sph_reduced_iter)) {
    calc_surf_rad(n_profile, n_layer, tau.p, ms, ls_trunc, euler_factor, isolir, &i_direct(1, n_layer), mu_0.p, d_planck_flux_surface.p, n_brdf_basis_fnc, ls_brdf_trunc, f_brdf.p, rho_alb.p, brdf_sol.p, brdf_hemi.p, cgk.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, mu_v.p, up_lm.p, azim_factor.p, n_red_eigensystem, &eig_vec(1, 1, 1, i_above), &theta(1, 1, i_above), &source_bottom(1, 1, i_above), radiance.p, &weight_u(1, 1, 1, (1 + ((2 * n_red_eigensystem) * ((n_layer - 1))))), nd_profile, nd_layer, nd_direction, nd_viewing_level, nd_red_eigensystem, nd_max_order, nd_brdf_basis_fnc, nd_brdf_trunc);
    if ((ms == 0)) {
      calc_top_rad(n_profile, tau.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, mu_v.p, flux_down_inc.p, radiance.p, nd_profile, nd_layer, nd_direction, nd_viewing_level);
    }
  }
}

}  // namespace lfric::physics
