// calc_flux_ipa (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_flux_ipa.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/two_stream.hpp"
#include "physics/socrates/copy_clr_full.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// calc_flux_ipa (calc_flux_ipa.f90 lines 29-578)
void calc_flux_ipa(int& ierr, strctrl& control, strbound& bound, int n_profile, int n_layer, int n_cloud_top, lg l_scale_solar, double* adjust_solar_ke_p, int i_2stream, int i_solver, int i_scatter_method, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* flux_inc_direct_p, double* sec_0_p, double* d_planck_flux_surface_p, double* rho_alb_p, strsphgeo& sph, str_ss_prop& ss_prop, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, double* flux_direct_p, double* flux_total_p, lg l_clear, int& i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_profile_column, int nd_source_coeff) {
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_surf_alb_diff;
  using rad_pcf::ip_surf_alb_dir;
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, 2);
  Fa<int, 1> n_column_slv(n_column_slv_p, 1, nd_profile);
  Fa<int, 2> list_column_slv(list_column_slv_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_lyr_chn(i_clm_lyr_chn_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_cld_typ(i_clm_cld_typ_p, 1, nd_profile, 1, nd_column);
  Fa<double, 2> area_column(area_column_p, 1, nd_profile, 1, nd_column);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> flux_direct_clear(flux_direct_clear_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total_clear(flux_total_clear_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_FLUX_IPA";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int lp = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int ll_copy = uninit_value<int>();
  [[maybe_unused]] int icl = uninit_value<int>();
  [[maybe_unused]] int ics = uninit_value<int>();
  [[maybe_unused]] int icc = uninit_value<int>();
  [[maybe_unused]] int ict = uninit_value<int>();
  [[maybe_unused]] int n_long = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> target; target.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 1> weight_long; weight_long.allocate(1, nd_profile_column);
  [[maybe_unused]] lg l_new = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] Fal<double, 2> tau_long; tau_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> tau_long_dir; tau_long_dir.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> omega_long; omega_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> asymmetry_long; asymmetry_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> adjust_solar_ke_long; adjust_solar_ke_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> sec_0_long; sec_0_long.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 2> diff_planck_long; diff_planck_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> diff_planck_2_long; diff_planck_2_long.allocate(1, nd_profile_column, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> flux_inc_direct_long; flux_inc_direct_long.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 1> flux_inc_down_long; flux_inc_down_long.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 1> d_planck_flux_surface_long; d_planck_flux_surface_long.allocate(1, nd_profile_column);
  [[maybe_unused]] Fal<double, 2> rho_alb_long; rho_alb_long.allocate(1, nd_profile_column, 1, 2);
  [[maybe_unused]] Fal<double, 2> flux_direct_long; flux_direct_long.allocate(1, nd_profile_column, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_total_long; flux_total_long.allocate(1, nd_profile_column, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> tau_clr_f;
  [[maybe_unused]] Fal<double, 2> tau_clr_dir_f;
  [[maybe_unused]] Fal<double, 2> omega_clr_f;
  [[maybe_unused]] Fal<double, 3> phase_fnc_clr_f;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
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
        { const int _e5 = (n_cloud_top - 1);
        for (i = 1; i <= _e5; ++i) {
          tau_long(ll, i) = ss_prop.tau_clr(lp, i);
          omega_long(ll, i) = ss_prop.omega_clr(lp, i);
          asymmetry_long(ll, i) = ss_prop.phase_fnc_clr(lp, i, 1);
        } }
        { const int _e6 = n_layer;
        for (i = n_cloud_top; i <= _e6; ++i) {
          tau_long(ll, i) = ss_prop.tau(lp, i, 0);
          omega_long(ll, i) = ss_prop.omega(lp, i, 0);
          asymmetry_long(ll, i) = ss_prop.phase_fnc(lp, i, 1, 0);
        } }
        if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
          { const int _e7 = (n_cloud_top - 1);
          for (i = 1; i <= _e7; ++i) {
            tau_long_dir(ll, i) = ss_prop.tau_clr_dir(lp, i);
          } }
          { const int _e8 = n_layer;
          for (i = n_cloud_top; i <= _e8; ++i) {
            tau_long_dir(ll, i) = ss_prop.tau_dir(lp, i, 0);
          } }
        }
        l_new = false;
      } else {
        if ((ll > 1)) {
          ll_copy = (ll - 1);
        } else {
          ll_copy = n_long;
        }
        { const int _e9 = n_layer;
        for (i = 1; i <= _e9; ++i) {
          tau_long(ll, i) = tau_long(ll_copy, i);
          omega_long(ll, i) = omega_long(ll_copy, i);
          asymmetry_long(ll, i) = asymmetry_long(ll_copy, i);
        } }
        if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
          { const int _e10 = n_layer;
          for (i = 1; i <= _e10; ++i) {
            tau_long_dir(ll, i) = tau_long_dir(ll_copy, i);
          } }
        }
      }
      { while ((icl < list_column_slv(lp, ics))) {
        icc = i_clm_lyr_chn(lp, icl);
        ict = i_clm_cld_typ(lp, icl);
        tau_long(ll, icc) = ss_prop.tau(lp, icc, ict);
        omega_long(ll, icc) = ss_prop.omega(lp, icc, ict);
        asymmetry_long(ll, icc) = ss_prop.phase_fnc(lp, icc, 1, ict);
        icl = (icl + 1);
      } }
      if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
        { while ((icl < list_column_slv(lp, ics))) {
          icc = i_clm_lyr_chn(lp, icl);
          ict = i_clm_cld_typ(lp, icl);
          tau_long_dir(ll, icc) = ss_prop.tau_dir(lp, icc, ict);
          icl = (icl + 1);
        } }
      }
      if ((isolir == ip_solar)) {
        if (l_scale_solar) {
          { const int _e11 = n_layer;
          for (i = 1; i <= _e11; ++i) {
            adjust_solar_ke_long(ll, i) = adjust_solar_ke(lp, i);
          } }
        }
        sec_0_long(ll) = sec_0(lp);
        flux_inc_direct_long(ll) = flux_inc_direct(lp);
        d_planck_flux_surface_long(ll) = 0.0e+00;
      } else if ((isolir == ip_infra_red)) {
        d_planck_flux_surface_long(ll) = d_planck_flux_surface(lp);
        { const int _e12 = n_layer;
        for (i = 1; i <= _e12; ++i) {
          diff_planck_long(ll, i) = diff_planck(lp, i);
        } }
        if (l_ir_source_quad) {
          { const int _e13 = n_layer;
          for (i = 1; i <= _e13; ++i) {
            diff_planck_2_long(ll, i) = diff_planck_2(lp, i);
          } }
        }
      }
      flux_inc_down_long(ll) = flux_inc_down(lp);
      rho_alb_long(ll, ip_surf_alb_dir) = rho_alb(lp, ip_surf_alb_dir);
      rho_alb_long(ll, ip_surf_alb_diff) = rho_alb(lp, ip_surf_alb_diff);
      weight_long(ll) = area_column(lp, icl);
      ics = (ics + 1);
      if ((ics > n_column_slv(lp))) {
        lp = (lp + 1);
        l_new = true;
      }
    } }
    n_long = ll;
    two_stream(ierr, control, bound, n_long, n_layer, i_2stream, i_solver, i_scatter_method, l_scale_solar, adjust_solar_ke_long.p, isolir, diff_planck_long.p, l_ir_source_quad, diff_planck_2_long.p, flux_inc_down_long.p, flux_inc_direct_long.p, sec_0_long.p, &rho_alb_long(1, ip_surf_alb_diff), &rho_alb_long(1, ip_surf_alb_dir), d_planck_flux_surface_long.p, sph, tau_long_dir.p, tau_long.p, omega_long.p, &asymmetry_long(1, 1), flux_direct_long.p, flux_total_long.p, nd_profile_column, nd_layer, nd_source_coeff);
    { const int _e14 = ((2 * n_layer) + 2);
    for (i = 1; i <= _e14; ++i) {
      { const int _e15 = n_long;
      for (ll = 1; ll <= _e15; ++ll) {
        l = target(ll);
        flux_total(l, i) = (flux_total(l, i) + (weight_long(ll) * flux_total_long(ll, i)));
      } }
    } }
    if ((isolir == ip_solar)) {
      { const int _e16 = n_layer;
      for (i = 0; i <= _e16; ++i) {
        { const int _e17 = n_long;
        for (ll = 1; ll <= _e17; ++ll) {
          l = target(ll);
          flux_direct(l, i) = (flux_direct(l, i) + (weight_long(ll) * flux_direct_long(ll, i)));
        } }
      } }
    }
  } }
  if (l_clear) {
    tau_clr_f.allocate(1, nd_profile, 1, nd_layer);
    tau_clr_dir_f.allocate(1, nd_profile, 1, nd_layer);
    omega_clr_f.allocate(1, nd_profile, 1, nd_layer);
    phase_fnc_clr_f.allocate(1, nd_profile, 1, nd_layer, 1, 1);
    copy_clr_full(n_profile, n_layer, n_cloud_top, control, 1, ss_prop.tau_clr.p, ss_prop.tau_clr_dir.p, ss_prop.omega_clr.p, ss_prop.phase_fnc_clr.p, ss_prop.tau.p, ss_prop.tau_dir.p, ss_prop.omega.p, ss_prop.phase_fnc.p, tau_clr_f.p, tau_clr_dir_f.p, omega_clr_f.p, phase_fnc_clr_f.p, nd_profile, nd_layer, nd_layer_clr, id_ct, 1);
    two_stream(ierr, control, bound, n_profile, n_layer, i_2stream, i_solver_clear, i_scatter_method, l_scale_solar, adjust_solar_ke.p, isolir, diff_planck.p, l_ir_source_quad, diff_planck_2.p, flux_inc_down.p, flux_inc_direct.p, sec_0.p, &rho_alb(1, ip_surf_alb_diff), &rho_alb(1, ip_surf_alb_dir), d_planck_flux_surface.p, sph, tau_clr_dir_f.p, tau_clr_f.p, omega_clr_f.p, &phase_fnc_clr_f(1, 1, 1), flux_direct_clear.p, flux_total_clear.p, nd_profile, nd_layer, nd_source_coeff);
    tau_clr_f.deallocate();
    tau_clr_dir_f.deallocate();
    omega_clr_f.deallocate();
    phase_fnc_clr_f.deallocate();
  }
}

}  // namespace lfric::physics
