// monochromatic_radiance_tseq (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/monochromatic_radiance_tseq.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/copy_clr_full.hpp"
#include "physics/socrates/two_stream.hpp"
#include "physics/socrates/calc_actinic_flux_mod.hpp"
#include "physics/socrates/mcica_column.hpp"
#include "physics/socrates/mix_column.hpp"
#include "physics/socrates/triple_column.hpp"
#include "physics/socrates/calc_flux_ipa.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// monochromatic_radiance_tseq (monochromatic_radiance_tseq.f90 lines 31-607)
void monochromatic_radiance_tseq(int& ierr, strctrl& control, strcld& cld, strbound& bound, int n_profile, int n_layer, int i_2stream, int i_solver, int i_scatter_method, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* sec_0_p, double* flux_inc_direct_p, double* flux_inc_down_p, double* d_planck_flux_surface_p, double* rho_alb_p, strsphgeo& sph, str_ss_prop& ss_prop, int i_cloud, int n_cloud_top, int index_subcol, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, double* flux_direct_p, double* flux_total_p, lg l_actinic, double* actinic_flux_p, lg l_clear, int i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, double* actinic_flux_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_source_coeff, int nd_max_order) {
  using rad_pcf::ip_cloud_clear;
  using rad_pcf::ip_surf_alb_diff;
  using rad_pcf::ip_surf_alb_dir;
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::ip_cloud_triple;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_cloud_mix_max;
  using rad_pcf::ip_cloud_mix_random;
  using rad_pcf::ip_cloud_part_corr;
  using rad_pcf::ip_cloud_part_corr_cnv;
  using rad_pcf::ip_cloud_column_max;
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, 2);
  Fa<int, 1> i_region_cloud(i_region_cloud_p, 1, nd_cloud_type);
  Fa<double, 3> frac_region(frac_region_p, 1, nd_profile, id_ct, nd_layer, 1, nd_region);
  Fa<double, 2> w_free(w_free_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> cloud_overlap(cloud_overlap_p, 1, nd_profile, (id_ct - 1), nd_layer, 1, nd_overlap_coeff);
  Fa<int, 1> n_column_slv(n_column_slv_p, 1, nd_profile);
  Fa<int, 2> list_column_slv(list_column_slv_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_lyr_chn(i_clm_lyr_chn_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_cld_typ(i_clm_cld_typ_p, 1, nd_profile, 1, nd_column);
  Fa<double, 2> area_column(area_column_p, 1, nd_profile, 1, nd_column);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux(actinic_flux_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> flux_direct_clear(flux_direct_clear_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total_clear(flux_total_clear_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux_clear(actinic_flux_clear_p, 1, nd_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MONOCHROMATIC_RADIANCE_TSEQ";
  [[maybe_unused]] int nd_profile_column = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> tau_clr_f;
  [[maybe_unused]] Fal<double, 2> tau_clr_dir_f;
  [[maybe_unused]] Fal<double, 2> omega_clr_f;
  [[maybe_unused]] Fal<double, 3> phase_fnc_clr_f;
  [[maybe_unused]] Fal<double, 2> tau_abs;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((i_cloud == ip_cloud_clear)) {
    tau_clr_f.allocate(1, nd_profile, 1, nd_layer);
    tau_clr_dir_f.allocate(1, nd_profile, 1, nd_layer);
    omega_clr_f.allocate(1, nd_profile, 1, nd_layer);
    phase_fnc_clr_f.allocate(1, nd_profile, 1, nd_layer, 1, 1);
    copy_clr_full(n_profile, n_layer, n_cloud_top, control, 1, ss_prop.tau_clr.p, ss_prop.tau_clr_dir.p, ss_prop.omega_clr.p, ss_prop.phase_fnc_clr.p, ss_prop.tau.p, ss_prop.tau_dir.p, ss_prop.omega.p, ss_prop.phase_fnc.p, tau_clr_f.p, tau_clr_dir_f.p, omega_clr_f.p, phase_fnc_clr_f.p, nd_profile, nd_layer, nd_layer_clr, id_ct, 1);
    two_stream(ierr, control, bound, n_profile, n_layer, i_2stream, i_solver, i_scatter_method, l_scale_solar, adjust_solar_ke.p, isolir, diff_planck.p, l_ir_source_quad, diff_planck_2.p, flux_inc_down.p, flux_inc_direct.p, sec_0.p, &rho_alb(1, ip_surf_alb_diff), &rho_alb(1, ip_surf_alb_dir), d_planck_flux_surface.p, sph, tau_clr_dir_f.p, tau_clr_f.p, omega_clr_f.p, &phase_fnc_clr_f(1, 1, 1), flux_direct.p, flux_total.p, nd_profile, nd_layer, nd_source_coeff);
    if (l_actinic) {
      tau_abs.allocate(1, nd_profile, 1, nd_layer);
      { const int _e1 = n_layer;
      for (i = 1; i <= _e1; ++i) {
        { const int _e2 = n_profile;
        for (l = 1; l <= _e2; ++l) {
          tau_abs(l, i) = (tau_clr_f(l, i) * ((1.0 - omega_clr_f(l, i))));
        } }
      } }
      calc_actinic_flux(control, sph.allsky, sph.common, n_profile, n_layer, tau_abs.p, flux_total.p, flux_direct.p, sec_0.p, l_scale_solar, adjust_solar_ke.p, actinic_flux.p, nd_profile, nd_layer);
      tau_abs.deallocate();
    }
    tau_clr_f.deallocate();
    tau_clr_dir_f.deallocate();
    omega_clr_f.deallocate();
    phase_fnc_clr_f.deallocate();
    if (l_clear) {
      if ((isolir == ip_solar)) {
        { const int _e3 = n_layer;
        for (i = 0; i <= _e3; ++i) {
          { const int _e4 = n_profile;
          for (l = 1; l <= _e4; ++l) {
            flux_direct_clear(l, i) = flux_direct(l, i);
          } }
        } }
        if (control.l_spherical_solar) {
          { const int _e5 = (n_layer + 1);
          for (i = 0; i <= _e5; ++i) {
            { const int _e6 = n_profile;
            for (l = 1; l <= _e6; ++l) {
              sph.clear.flux_direct(l, i) = sph.allsky.flux_direct(l, i);
            } }
          } }
          { const int _e7 = n_layer;
          for (i = 1; i <= _e7; ++i) {
            { const int _e8 = n_profile;
            for (l = 1; l <= _e8; ++l) {
              sph.clear.flux_direct_div(l, i) = sph.allsky.flux_direct_div(l, i);
            } }
          } }
        }
      }
      { const int _e9 = ((2 * n_layer) + 2);
      for (i = 1; i <= _e9; ++i) {
        { const int _e10 = n_profile;
        for (l = 1; l <= _e10; ++l) {
          flux_total_clear(l, i) = flux_total(l, i);
        } }
      } }
      if (l_actinic) {
        { const int _e11 = n_layer;
        for (i = 1; i <= _e11; ++i) {
          { const int _e12 = n_profile;
          for (l = 1; l <= _e12; ++l) {
            actinic_flux_clear(l, i) = actinic_flux(l, i);
          } }
        } }
      }
    }
  } else if ((i_cloud == ip_cloud_mcica)) {
    mcica_column(ierr, control, cld, bound, n_profile, n_layer, i_2stream, i_solver, i_scatter_method, l_scale_solar, adjust_solar_ke.p, isolir, diff_planck.p, l_ir_source_quad, diff_planck_2.p, flux_inc_down.p, flux_inc_direct.p, sec_0.p, &rho_alb(1, ip_surf_alb_diff), &rho_alb(1, ip_surf_alb_dir), d_planck_flux_surface.p, sph, ss_prop, n_cloud_top, index_subcol, flux_direct.p, flux_total.p, l_actinic, actinic_flux.p, l_clear, flux_direct_clear.p, flux_total_clear.p, actinic_flux_clear.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_source_coeff, nd_cloud_type);
  } else if (((((i_cloud == ip_cloud_mix_max)) || ((i_cloud == ip_cloud_mix_random))) || ((((i_cloud == ip_cloud_part_corr)) && ((n_region == 2)))))) {
    mix_column(ierr, control, bound, n_profile, n_layer, k_clr, i_2stream, i_solver, i_scatter_method, l_scale_solar, adjust_solar_ke.p, isolir, diff_planck.p, l_ir_source_quad, diff_planck_2.p, flux_inc_down.p, flux_inc_direct.p, sec_0.p, &rho_alb(1, ip_surf_alb_diff), &rho_alb(1, ip_surf_alb_dir), d_planck_flux_surface.p, sph, ss_prop, n_cloud_top, cld.n_cloud_type, cld.frac_cloud.p, w_free.p, cld.w_cloud.p, cloud_overlap.p, flux_direct.p, flux_total.p, l_clear, i_solver_clear, flux_direct_clear.p, flux_total_clear.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_max_order, nd_source_coeff, nd_cloud_type, nd_overlap_coeff);
  } else if ((((i_cloud == ip_cloud_triple)) || ((((i_cloud == ip_cloud_part_corr_cnv)) && ((n_region == 3)))))) {
    triple_column(ierr, control, bound, n_profile, n_layer, i_2stream, i_solver, i_scatter_method, l_scale_solar, adjust_solar_ke.p, isolir, diff_planck.p, l_ir_source_quad, diff_planck_2.p, flux_inc_down.p, flux_inc_direct.p, sec_0.p, &rho_alb(1, ip_surf_alb_diff), &rho_alb(1, ip_surf_alb_dir), d_planck_flux_surface.p, sph, ss_prop, n_cloud_top, cld.n_cloud_type, cld.frac_cloud.p, n_region, i_region_cloud.p, frac_region.p, w_free.p, cld.w_cloud.p, cloud_overlap.p, flux_direct.p, flux_total.p, l_clear, i_solver_clear, flux_direct_clear.p, flux_total_clear.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_max_order, nd_source_coeff, nd_cloud_type, nd_region, nd_overlap_coeff);
  } else if ((i_cloud == ip_cloud_column_max)) {
    nd_profile_column = std::max<int>(1, n_profile);
    { const int _e13 = n_profile;
    for (l = 1; l <= _e13; ++l) {
      nd_profile_column = std::max<int>(nd_profile_column, n_column_slv(l));
    } }
    calc_flux_ipa(ierr, control, bound, n_profile, n_layer, n_cloud_top, l_scale_solar, adjust_solar_ke.p, i_2stream, i_solver, i_scatter_method, isolir, diff_planck.p, l_ir_source_quad, diff_planck_2.p, flux_inc_down.p, flux_inc_direct.p, sec_0.p, d_planck_flux_surface.p, rho_alb.p, sph, ss_prop, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, flux_direct.p, flux_total.p, l_clear, i_solver_clear, flux_direct_clear.p, flux_total_clear.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_profile_column, nd_source_coeff);
  }
}

}  // namespace lfric::physics
