// calc_radiance_ipa (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_radiance_ipa.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/sph_solver.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// calc_radiance_ipa (calc_radiance_ipa.f90 lines 29-734)
void calc_radiance_ipa(int n_profile, int n_layer, int n_cloud_top, int n_order_phase, int ms_min, int ms_max, int* ls_local_trunc_p, int i_truncation, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, lg l_rescale, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* zen_0_p, double* d_planck_flux_surface_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, str_ss_prop& ss_prop, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* flux_direct_p, double* flux_total_p, double* i_direct_p, double* radiance_p, double* j_radiance_p, int nd_profile, int nd_layer, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_red_eigensystem, int nd_sph_equation, int nd_sph_diagonal, int nd_sph_cf_weight, int nd_sph_u_range, int nd_viewing_level, int nd_direction, int nd_profile_column) {
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_sph_mode_flux;
  using rad_pcf::ip_sph_reduced_iter;
  using rad_pcf::ip_sph_mode_rad;
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_profile, 1, nd_sph_coeff);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> zen_0(zen_0_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, nd_brdf_basis_fnc);
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 3> brdf_sol(brdf_sol_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 3> brdf_hemi(brdf_hemi_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<int, 1> n_column_slv(n_column_slv_p, 1, nd_profile);
  Fa<int, 2> list_column_slv(list_column_slv_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_lyr_chn(i_clm_lyr_chn_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_cld_typ(i_clm_cld_typ_p, 1, nd_profile, 1, nd_column);
  Fa<double, 2> area_column(area_column_p, 1, nd_profile, 1, nd_column);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 3> direction(direction_p, 1, nd_radiance_profile, 1, nd_direction, 1, 2);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> i_direct(i_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 3> radiance(radiance_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  Fa<double, 2> j_radiance(j_radiance_p, 1, nd_j_profile, 1, nd_viewing_level);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_RADIANCE_IPA";
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int ms = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int lp = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int ll_copy = uninit_value<int>();
  [[maybe_unused]] int icl = uninit_value<int>();
  [[maybe_unused]] int ics = uninit_value<int>();
  [[maybe_unused]] int icc = uninit_value<int>();
  [[maybe_unused]] int ict = uninit_value<int>();
  [[maybe_unused]] int n_long = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> target; target.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 1> weight_column; weight_column.allocate(1, nd_profile_column);
  [[maybe_unused]] lg l_new = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] Fal<double, 2> tau_long; tau_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> omega_long; omega_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> phase_fnc_long; phase_fnc_long.allocate(1, nd_profile_column, 1, nd_layer, 1, nd_max_order);
  [[maybe_unused]] Fal<double, 3> phase_fnc_solar_long; phase_fnc_solar_long.allocate(1, nd_profile_column, 1, nd_layer, 1, nd_direction);
  [[maybe_unused]] Fal<double, 2> forward_scatter_long; forward_scatter_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> adjust_solar_ke_long; adjust_solar_ke_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> zen_0_long; zen_0_long.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 2> uplm_sol_long; uplm_sol_long.allocate(1, nd_profile_column, 1, nd_sph_coeff);
  [[maybe_unused]] Fal<double, 2> diff_planck_long; diff_planck_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> diff_planck_2_long; diff_planck_2_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> flux_inc_down_long; flux_inc_down_long.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 1> d_planck_flux_surface_long; d_planck_flux_surface_long.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 2> rho_alb_long; rho_alb_long.allocate(1, nd_profile_column, 1, nd_brdf_basis_fnc);
  [[maybe_unused]] Fal<double, 3> brdf_sol_long; brdf_sol_long.allocate(1, nd_profile_column, 1, nd_brdf_basis_fnc, 1, nd_direction);
  [[maybe_unused]] Fal<double, 3> brdf_hemi_long; brdf_hemi_long.allocate(1, nd_profile_column, 1, nd_brdf_basis_fnc, 1, nd_direction);
  [[maybe_unused]] Fal<double, 3> direction_long; direction_long.allocate(1, nd_profile_column, 1, nd_direction, 1, 2);
  [[maybe_unused]] Fal<double, 2> flux_direct_column; flux_direct_column.allocate(1, nd_profile_column, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_total_column; flux_total_column.allocate(1, nd_profile_column, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> i_direct_column; i_direct_column.allocate(1, nd_profile_column, 0, nd_layer);
  [[maybe_unused]] Fal<double, 3> radiance_column; radiance_column.allocate(1, nd_profile_column, 1, nd_viewing_level, 1, nd_direction);
  [[maybe_unused]] Fal<double, 2> photolysis_column; photolysis_column.allocate(1, nd_profile_column, 1, nd_viewing_level);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((i_sph_mode == ip_sph_mode_flux)) {
    { const int _e1 = ((2 * n_layer) + 2);
    for (i = 1; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        flux_total(l, i) = 0.0e+00;
      } }
    } }
    if ((isolir == ip_solar)) {
      { const int _e3 = n_layer;
      for (i = 0; i <= _e3; ++i) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          flux_direct(l, i) = 0.0e+00;
        } }
      } }
    }
  } else {
    { const int _e5 = n_direction;
    for (id = 1; id <= _e5; ++id) {
      { const int _e6 = n_viewing_level;
      for (i = 1; i <= _e6; ++i) {
        { const int _e7 = n_profile;
        for (l = 1; l <= _e7; ++l) {
          radiance(l, i, id) = 0.0e+00;
        } }
      } }
    } }
    { const int _e8 = n_viewing_level;
    for (i = 1; i <= _e8; ++i) {
      { const int _e9 = n_profile;
      for (l = 1; l <= _e9; ++l) {
        j_radiance(l, i) = 0.0e+00;
      } }
    } }
    if ((isolir == ip_solar)) {
      { const int _e10 = n_layer;
      for (i = 1; i <= _e10; ++i) {
        { const int _e11 = n_profile;
        for (l = 1; l <= _e11; ++l) {
          i_direct(l, i) = 0.0e+00;
        } }
      } }
    }
  }
  lp = 1;
  l_new = true;
  { while ((lp <= n_profile)) {
    ll = 0;
    { while ((((ll < nd_profile_column)) && ((lp <= n_profile)))) {
      ll = (ll + 1);
      target(ll) = lp;
      if (l_new) {
        icl = 1;
        ics = 1;
        { const int _e12 = (n_cloud_top - 1);
        for (i = 1; i <= _e12; ++i) {
          tau_long(ll, i) = ss_prop.tau_clr(lp, i);
          omega_long(ll, i) = ss_prop.omega_clr(lp, i);
          { const int _e13 = n_order_phase;
          for (ls = 1; ls <= _e13; ++ls) {
            phase_fnc_long(ll, i, ls) = ss_prop.phase_fnc_clr(lp, i, ls);
          } }
        } }
        { const int _e14 = n_layer;
        for (i = n_cloud_top; i <= _e14; ++i) {
          tau_long(ll, i) = ss_prop.tau(lp, i, 0);
          omega_long(ll, i) = ss_prop.omega(lp, i, 0);
          { const int _e15 = n_order_phase;
          for (ls = 1; ls <= _e15; ++ls) {
            phase_fnc_long(ll, i, ls) = ss_prop.phase_fnc(lp, i, ls, 0);
          } }
        } }
        if ((i_sph_algorithm == ip_sph_reduced_iter)) {
          { const int _e16 = n_direction;
          for (id = 1; id <= _e16; ++id) {
            { const int _e17 = (n_cloud_top - 1);
            for (i = 1; i <= _e17; ++i) {
              phase_fnc_solar_long(ll, i, id) = ss_prop.phase_fnc_solar_clr(lp, i, id);
            } }
            { const int _e18 = n_layer;
            for (i = n_cloud_top; i <= _e18; ++i) {
              phase_fnc_solar_long(ll, i, id) = ss_prop.phase_fnc_solar(lp, i, id, 0);
            } }
          } }
          if (l_rescale) {
            { const int _e19 = (n_cloud_top - 1);
            for (i = 1; i <= _e19; ++i) {
              forward_scatter_long(ll, i) = ss_prop.forward_scatter_clr(lp, i);
            } }
            { const int _e20 = n_layer;
            for (i = n_cloud_top; i <= _e20; ++i) {
              forward_scatter_long(ll, i) = ss_prop.forward_scatter(lp, i, 0);
            } }
          }
        }
        l_new = false;
      } else {
        if ((ll > 1)) {
          ll_copy = (ll - 1);
        } else {
          ll_copy = n_long;
        }
        { const int _e21 = n_layer;
        for (i = 1; i <= _e21; ++i) {
          tau_long(ll, i) = tau_long(ll_copy, i);
          omega_long(ll, i) = omega_long(ll_copy, i);
          { const int _e22 = n_order_phase;
          for (ls = 1; ls <= _e22; ++ls) {
            phase_fnc_long(ll, i, ls) = phase_fnc_long(ll_copy, i, ls);
          } }
        } }
        if ((i_sph_algorithm == ip_sph_reduced_iter)) {
          { const int _e23 = n_direction;
          for (id = 1; id <= _e23; ++id) {
            { const int _e24 = n_layer;
            for (i = 1; i <= _e24; ++i) {
              phase_fnc_solar_long(ll, i, id) = phase_fnc_solar_long(ll_copy, i, id);
            } }
          } }
          if (l_rescale) {
            { const int _e25 = n_layer;
            for (i = 1; i <= _e25; ++i) {
              forward_scatter_long(ll, i) = forward_scatter_long(ll_copy, i);
            } }
          }
        }
      }
      { while ((icl < list_column_slv(lp, ics))) {
        icc = i_clm_lyr_chn(lp, icl);
        ict = i_clm_cld_typ(lp, icl);
        tau_long(ll, icc) = ss_prop.tau(lp, icc, ict);
        omega_long(ll, icc) = ss_prop.omega(lp, icc, ict);
        { const int _e26 = n_order_phase;
        for (ls = 1; ls <= _e26; ++ls) {
          phase_fnc_long(ll, icc, ls) = ss_prop.phase_fnc(lp, icc, ls, ict);
        } }
        if ((i_sph_algorithm == ip_sph_reduced_iter)) {
          { const int _e27 = n_direction;
          for (id = 1; id <= _e27; ++id) {
            phase_fnc_solar_long(ll, icc, id) = ss_prop.phase_fnc_solar(lp, icc, id, ict);
          } }
          if (l_rescale) {
            forward_scatter_long(ll, icc) = ss_prop.forward_scatter(lp, icc, ict);
          }
        }
        icl = (icl + 1);
      } }
      if ((isolir == ip_solar)) {
        if (l_scale_solar) {
          { const int _e28 = n_layer;
          for (i = 1; i <= _e28; ++i) {
            adjust_solar_ke_long(ll, i) = adjust_solar_ke(lp, i);
          } }
        }
        zen_0_long(ll) = zen_0(lp);
        i_direct_column(ll, 0) = i_direct(lp, 0);
        { const int _e29 = ms_max;
        for (ms = ms_min; ms <= _e29; ++ms) {
          { const int _e30 = (ls_local_trunc(ms) + 1);
          for (ls = ms; ls <= _e30; ++ls) {
            js = ((ia_sph_mm(ms) + ls) - ms);
            uplm_sol_long(ll, js) = uplm_sol(lp, js);
          } }
        } }
        if ((i_sph_algorithm == ip_sph_reduced_iter)) {
          { const int _e31 = n_direction;
          for (id = 1; id <= _e31; ++id) {
            { const int _e32 = n_brdf_basis_fnc;
            for (j = 1; j <= _e32; ++j) {
              brdf_sol_long(ll, j, id) = brdf_sol(lp, j, id);
            } }
          } }
        }
      } else if ((isolir == ip_infra_red)) {
        d_planck_flux_surface_long(ll) = d_planck_flux_surface(lp);
        { const int _e33 = n_layer;
        for (i = 1; i <= _e33; ++i) {
          diff_planck_long(ll, i) = diff_planck(lp, i);
        } }
        if (l_ir_source_quad) {
          { const int _e34 = n_layer;
          for (i = 1; i <= _e34; ++i) {
            diff_planck_2_long(ll, i) = diff_planck_2(lp, i);
          } }
        }
        if ((i_sph_algorithm == ip_sph_reduced_iter)) {
          { const int _e35 = n_direction;
          for (id = 1; id <= _e35; ++id) {
            { const int _e36 = n_brdf_basis_fnc;
            for (j = 1; j <= _e36; ++j) {
              brdf_hemi_long(ll, j, id) = brdf_hemi(lp, j, id);
            } }
          } }
        }
      }
      if ((i_sph_mode == ip_sph_mode_rad)) {
        { const int _e37 = n_direction;
        for (id = 1; id <= _e37; ++id) {
          direction_long(ll, id, 1) = direction(lp, id, 1);
          direction_long(ll, id, 2) = direction(lp, id, 2);
        } }
      }
      flux_inc_down_long(ll) = flux_inc_down(lp);
      { const int _e38 = n_brdf_basis_fnc;
      for (js = 1; js <= _e38; ++js) {
        rho_alb_long(ll, js) = rho_alb(lp, js);
      } }
      weight_column(ll) = area_column(lp, icl);
      ics = (ics + 1);
      if ((ics > n_column_slv(lp))) {
        lp = (lp + 1);
        l_new = true;
      }
    } }
    n_long = ll;
    sph_solver(n_long, n_layer, ms_min, ms_max, i_truncation, ls_local_trunc.p, cg_coeff.p, uplm_zero.p, ia_sph_mm.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, isolir, l_scale_solar, adjust_solar_ke_long.p, i_direct_column.p, zen_0_long.p, uplm_sol_long.p, diff_planck_long.p, flux_inc_down_long.p, l_ir_source_quad, diff_planck_2_long.p, tau_long.p, omega_long.p, phase_fnc_long.p, phase_fnc_solar_long.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb_long.p, f_brdf.p, brdf_sol_long.p, brdf_hemi_long.p, d_planck_flux_surface_long.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction_long.p, flux_direct_column.p, flux_total_column.p, radiance_column.p, photolysis_column.p, nd_profile_column, nd_layer, nd_profile_column, nd_profile_column, nd_profile_column, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_red_eigensystem, nd_sph_equation, nd_sph_diagonal, nd_sph_cf_weight, nd_sph_u_range, nd_viewing_level, nd_direction);
    if ((i_sph_mode == ip_sph_mode_flux)) {
      { const int _e39 = ((2 * n_layer) + 2);
      for (i = 1; i <= _e39; ++i) {
        { const int _e40 = n_long;
        for (ll = 1; ll <= _e40; ++ll) {
          l = target(ll);
          flux_total(l, i) = (flux_total(l, i) + (weight_column(ll) * flux_total_column(ll, i)));
        } }
      } }
      if ((isolir == ip_solar)) {
        { const int _e41 = n_layer;
        for (i = 0; i <= _e41; ++i) {
          { const int _e42 = n_long;
          for (ll = 1; ll <= _e42; ++ll) {
            l = target(ll);
            flux_direct(l, i) = (flux_direct(l, i) + (weight_column(ll) * flux_direct_column(ll, i)));
          } }
        } }
      }
    } else {
      { const int _e43 = n_direction;
      for (id = 1; id <= _e43; ++id) {
        { const int _e44 = n_viewing_level;
        for (i = 1; i <= _e44; ++i) {
          { const int _e45 = n_long;
          for (ll = 1; ll <= _e45; ++ll) {
            l = target(ll);
            radiance(l, i, id) = (radiance(l, i, id) + (weight_column(ll) * radiance_column(ll, i, id)));
          } }
        } }
      } }
      { const int _e46 = n_viewing_level;
      for (i = 1; i <= _e46; ++i) {
        { const int _e47 = n_long;
        for (ll = 1; ll <= _e47; ++ll) {
          l = target(ll);
          j_radiance(l, i) = (j_radiance(l, i) + (weight_column(ll) * photolysis_column(ll, i)));
        } }
      } }
      if ((isolir == ip_solar)) {
        { const int _e48 = n_layer;
        for (i = 1; i <= _e48; ++i) {
          { const int _e49 = n_long;
          for (ll = 1; ll <= _e49; ++ll) {
            l = target(ll);
            i_direct(l, i) = (i_direct(l, i) + (weight_column(ll) * i_direct_column(ll, i)));
          } }
        } }
      }
    }
  } }
}

}  // namespace lfric::physics
