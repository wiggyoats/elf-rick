// sph_solver (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/sph_solver.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/eval_uplm.hpp"
#include "physics/socrates/hemi_sph_integ.hpp"
#include "physics/socrates/cg_kappa_ms.hpp"
#include "physics/socrates/build_sph_matrix.hpp"
#include "physics/socrates/sph_matrix_solver.hpp"
#include "physics/socrates/increment_rad_cf.hpp"
#include "physics/socrates/single_scat_sol.hpp"

namespace lfric::physics {

// sph_solver (sph_solver.f90 lines 29-534)
void sph_solver(int n_profile, int n_layer, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double* cg_coeff_p, double* uplm_zero_p, int* ia_sph_mm_p, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, int isolir, lg l_scale_solar, double* adjust_solar_ke_p, double* i_direct_p, double* mu_0_p, double* uplm_sol_p, double* diff_planck_p, double* flux_inc_down_p, lg l_ir_source_quad, double* diff_planck_2_p, double* tau_p, double* omega_p, double* phase_fnc_p, double* phase_fnc_solar_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, double* d_planck_flux_surface_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* flux_direct_p, double* flux_total_p, double* radiance_mono_p, double* photolysis_p, int nd_profile, int nd_layer, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_red_eigensystem, int nd_sph_equation, int nd_sph_diagonal, int nd_sph_cf_weight, int nd_sph_u_range, int nd_viewing_level, int nd_direction) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_sph_direct;
  using rad_pcf::ip_sph_mode_flux;
  using rad_pcf::ip_sph_mode_rad;
  using rad_pcf::ip_sph_reduced_iter;
  using rad_pcf::ip_trunc_adaptive;
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> i_direct(i_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_profile, 1, nd_sph_coeff);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> omega(omega_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> phase_fnc(phase_fnc_p, 1, nd_profile, 1, nd_layer, 1, nd_max_order);
  Fa<double, 3> phase_fnc_solar(phase_fnc_solar_p, 1, nd_radiance_profile, 1, nd_layer, 1, nd_direction);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, nd_brdf_basis_fnc);
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 3> brdf_sol(brdf_sol_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 3> brdf_hemi(brdf_hemi_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 3> direction(direction_p, 1, nd_radiance_profile, 1, nd_direction, 1, 2);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 3> radiance_mono(radiance_mono_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  Fa<double, 2> photolysis(photolysis_p, 1, nd_j_profile, 1, nd_viewing_level);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SPH_SOLVER";
  [[maybe_unused]] int ms = uninit_value<int>();
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] int n_red_eigensystem = uninit_value<int>();
  [[maybe_unused]] int n_equation = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> kappa; kappa.allocate(1, (nd_max_order / 2), 1, (nd_max_order / 2));
  [[maybe_unused]] Fal<double, 2> cgk; cgk.allocate(1, ((nd_brdf_trunc / 2) + 1), 1, nd_max_order);
  [[maybe_unused]] Fal<double, 3> up_lm; up_lm.allocate(1, nd_profile, 1, (nd_max_order + 1), 1, nd_direction);
  [[maybe_unused]] Fal<double, 4> weight_u; weight_u.allocate(1, nd_profile, 1, nd_viewing_level, 1, nd_sph_cf_weight, 1, nd_sph_u_range);
  [[maybe_unused]] Fal<double, 3> c_ylm; c_ylm.allocate(1, nd_profile, 1, nd_viewing_level, 1, (nd_max_order + 1));
  [[maybe_unused]] Fal<double, 3> a; a.allocate(1, nd_profile, 1, nd_sph_equation, 1, nd_sph_diagonal);
  [[maybe_unused]] Fal<double, 2> b; b.allocate(1, nd_profile, 1, nd_sph_equation);
  [[maybe_unused]] Fal<double, 2> upm; upm.allocate(1, nd_profile, 1, nd_sph_equation);
  [[maybe_unused]] Fal<double, 2> azim_factor; azim_factor.allocate(1, nd_profile, 1, nd_direction);
  [[maybe_unused]] int ls_trunc_calc = uninit_value<int>();
  [[maybe_unused]] int ls_brdf_trunc_calc = uninit_value<int>();
  [[maybe_unused]] int ls_significant = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((isolir == ip_solar)) {
    if (l_scale_solar) {
      { const int _e1 = n_layer;
      for (i = 1; i <= _e1; ++i) {
        { const int _e2 = n_profile;
        for (l = 1; l <= _e2; ++l) {
          i_direct(l, i) = ((i_direct(l, (i - 1)) * adjust_solar_ke(l, i)) * std::exp((-(tau(l, i) / mu_0(l)))));
        } }
      } }
    } else {
      { const int _e3 = n_layer;
      for (i = 1; i <= _e3; ++i) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          i_direct(l, i) = (i_direct(l, (i - 1)) * std::exp((-(tau(l, i) / mu_0(l)))));
        } }
      } }
    }
  }
  if ((i_sph_mode == ip_sph_mode_rad)) {
    { const int _e5 = n_direction;
    for (id = 1; id <= _e5; ++id) {
      { const int _e6 = n_viewing_level;
      for (i = 1; i <= _e6; ++i) {
        { const int _e7 = n_profile;
        for (l = 1; l <= _e7; ++l) {
          radiance_mono(l, i, id) = 0.0e+00;
        } }
      } }
    } }
  }
  { const int _e8 = ms_max;
  for (ms = ms_min; ms <= _e8; ++ms) {
    if ((i_truncation == ip_trunc_adaptive)) {
      if ((ms == ms_min)) {
        ls_trunc_calc = ls_local_trunc(ms);
      } else {
        ls_trunc_calc = std::max<int>(((ms + 1)), ls_significant);
        ls_trunc_calc = (ls_trunc_calc + ((((ls_trunc_calc + ms) + 1)) % 2));
        ls_trunc_calc = std::min<int>(ls_trunc_calc, ls_local_trunc(ms));
      }
    } else {
      ls_trunc_calc = ls_local_trunc(ms);
    }
    if ((i_sph_mode == ip_sph_mode_rad)) {
      if ((ms == 0)) {
        { const int _e9 = n_direction;
        for (id = 1; id <= _e9; ++id) {
          { const int _e10 = n_profile;
          for (l = 1; l <= _e10; ++l) {
            azim_factor(l, id) = 1.0e+00;
          } }
        } }
      } else {
        { const int _e11 = n_direction;
        for (id = 1; id <= _e11; ++id) {
          { const int _e12 = n_profile;
          for (l = 1; l <= _e12; ++l) {
            azim_factor(l, id) = (2.0e+00 * std::cos((static_cast<double>(ms) * direction(l, id, 2))));
          } }
        } }
      }
      { const int _e13 = n_direction;
      for (id = 1; id <= _e13; ++id) {
        eval_uplm(ms, ls_trunc_calc, n_profile, &direction(1, id, 1), &up_lm(1, 1, id), nd_profile);
      } }
    }
    hemi_sph_integ(ls_trunc_calc, ms, &uplm_zero(ia_sph_mm(ms)), kappa.p, nd_max_order);
    ls_brdf_trunc_calc = std::min<int>(ls_brdf_trunc, (ls_trunc_calc - (ls_trunc_calc % 2)));
    cg_kappa_ms(ms, ls_trunc_calc, ls_brdf_trunc_calc, cg_coeff.p, kappa.p, cgk.p, nd_max_order, nd_brdf_trunc);
    if ((((i_sph_mode == ip_sph_mode_flux)) || ((i_sph_algorithm == ip_sph_direct)))) {
      { const int _e14 = n_viewing_level;
      for (i = 1; i <= _e14; ++i) {
        { const int _e15 = ((ls_local_trunc(ms) + 1) - ms);
        for (lsr = 1; lsr <= _e15; ++lsr) {
          { const int _e16 = n_profile;
          for (l = 1; l <= _e16; ++l) {
            c_ylm(l, i, lsr) = 0.0e+00;
          } }
        } }
      } }
    }
    n_red_eigensystem = ((((ls_trunc_calc + 1) - ms)) / 2);
    build_sph_matrix(i_sph_algorithm, euler_factor, n_profile, n_layer, ls_trunc_calc, ms, n_red_eigensystem, &cg_coeff(ia_sph_mm(ms)), kappa.p, up_lm.p, isolir, i_direct.p, mu_0.p, &uplm_sol(1, ia_sph_mm(ms)), azim_factor.p, diff_planck.p, l_ir_source_quad, diff_planck_2.p, flux_inc_down.p, tau.p, omega.p, phase_fnc.p, ls_brdf_trunc_calc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, cgk.p, d_planck_flux_surface.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, &direction(1, 1, 1), a.p, b.p, c_ylm.p, weight_u.p, radiance_mono.p, nd_profile, nd_radiance_profile, nd_layer, nd_viewing_level, nd_direction, nd_max_order, nd_brdf_basis_fnc, nd_brdf_trunc, nd_red_eigensystem, nd_sph_equation, nd_sph_diagonal, nd_sph_cf_weight, nd_sph_u_range);
    n_equation = ((2 * n_layer) * n_red_eigensystem);
    sph_matrix_solver(n_profile, n_layer, n_red_eigensystem, a.p, b.p, upm.p, nd_profile, nd_sph_equation, nd_sph_diagonal);
    increment_rad_cf(n_profile, n_direction, azim_factor.p, n_viewing_level, i_rad_layer.p, i_sph_mode, i_sph_algorithm, ms, ls_trunc_calc, euler_factor, isolir, mu_0.p, kappa.p, up_lm.p, n_red_eigensystem, n_equation, weight_u.p, upm.p, i_direct.p, c_ylm.p, flux_direct.p, flux_total.p, radiance_mono.p, photolysis.p, nd_profile, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_direction, nd_viewing_level, nd_max_order, nd_sph_equation, nd_sph_cf_weight, nd_sph_u_range);
    if ((i_truncation == ip_trunc_adaptive)) {
      ls_significant = (ms + 1);
      { const int _e17 = ((ls_trunc_calc + 1) - ms);
      for (lsr = (ms + 2); lsr <= _e17; ++lsr) {
        { const int _e18 = n_viewing_level;
        for (i = 1; i <= _e18; ++i) {
          { const int _e19 = n_profile;
          for (l = 1; l <= _e19; ++l) {
            if ((std::abs(c_ylm(l, i, lsr)) > (accuracy_adaptive * std::abs(c_ylm(l, i, 1))))) ls_significant = ((lsr + ms) - 1);
          } }
        } }
      } }
    }
  } }
  if ((((i_sph_algorithm == ip_sph_reduced_iter)) && ((isolir == ip_solar)))) {
    single_scat_sol(n_profile, n_layer, n_direction, direction.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, i_direct.p, mu_0.p, tau.p, omega.p, phase_fnc_solar.p, radiance_mono.p, nd_profile, nd_radiance_profile, nd_layer, nd_direction, nd_viewing_level);
  }
}

}  // namespace lfric::physics
