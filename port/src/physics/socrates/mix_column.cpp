// mix_column (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/mix_column.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/set_n_source_coeff.hpp"
#include "physics/socrates/two_coeff.hpp"
#include "physics/socrates/ir_source.hpp"
#include "physics/socrates/two_coeff_cloud.hpp"
#include "physics/socrates/mixed_solar_source.hpp"
#include "physics/socrates/mix_app_scat.hpp"
#include "physics/socrates/solver_mix_direct.hpp"
#include "physics/socrates/solver_mix_direct_hogan.hpp"
#include "physics/socrates/column_solver.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// mix_column (mix_column.f90 lines 33-567)
void mix_column(int& ierr, strctrl& control, strbound& bound, int n_profile, int n_layer, int k_clr, int i_2stream, int i_solver, int i_scatter_method, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* flux_inc_direct_p, double* sec_0_p, double* diffuse_albedo_p, double* direct_albedo_p, double* d_planck_flux_surface_p, strsphgeo& sph, str_ss_prop& ss_prop, int n_cloud_top, int n_cloud_type, double* frac_cloud_p, double* w_free_p, double* w_cloud_p, double* cloud_overlap_p, double* flux_direct_p, double* flux_total_p, lg l_clear, int i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_max_order, int nd_source_coeff, int nd_cloud_type, int nd_overlap_coeff) {
  using rad_pcf::ip_solver_mix_app_scat;
  using rad_pcf::ip_solver_mix_direct;
  using rad_pcf::ip_solver_mix_direct_hogan;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_infra_red;
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 1> diffuse_albedo(diffuse_albedo_p, 1, nd_profile);
  Fa<double, 1> direct_albedo(direct_albedo_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 3> frac_cloud(frac_cloud_p, 1, nd_profile, id_ct, nd_layer, 1, nd_cloud_type);
  Fa<double, 2> w_free(w_free_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> w_cloud(w_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> cloud_overlap(cloud_overlap_p, 1, nd_profile, (id_ct - 1), nd_layer, 1, nd_overlap_coeff);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> flux_direct_clear(flux_direct_clear_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total_clear(flux_total_clear_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MIX_COLUMN";
  [[maybe_unused]] int n_source_coeff = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i_ovp_dn_ff = uninit_value<int>();
  [[maybe_unused]] int i_ovp_dn_fc = uninit_value<int>();
  [[maybe_unused]] int i_ovp_dn_cf = uninit_value<int>();
  [[maybe_unused]] int i_ovp_dn_cc = uninit_value<int>();
  [[maybe_unused]] int i_ovp_up_ff = uninit_value<int>();
  [[maybe_unused]] int i_ovp_up_fc = uninit_value<int>();
  [[maybe_unused]] int i_ovp_up_cf = uninit_value<int>();
  [[maybe_unused]] int i_ovp_up_cc = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> trans_free; trans_free.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> reflect_free; reflect_free.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_0_free; trans_0_free.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_0_free_dir; trans_0_free_dir.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> source_coeff_free; source_coeff_free.allocate(1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  [[maybe_unused]] Fal<double, 2> s_down_free; s_down_free.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> s_up_free; s_up_free.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> s_down_clear; s_down_clear.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> s_up_clear; s_up_clear.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_cloud; trans_cloud.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> reflect_cloud; reflect_cloud.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_0_cloud; trans_0_cloud.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_0_cloud_dir; trans_0_cloud_dir.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> source_coeff_cloud; source_coeff_cloud.allocate(1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  [[maybe_unused]] Fal<double, 2> s_down_cloud; s_down_cloud.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> s_up_cloud; s_up_cloud.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> source_ground_free; source_ground_free.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> source_ground_cloud; source_ground_cloud.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_direct_ground_cloud; flux_direct_ground_cloud.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  i_ovp_dn_ff = ((3 * k_clr) - 2);
  i_ovp_dn_fc = (k_clr + 1);
  i_ovp_dn_cf = (4 - k_clr);
  i_ovp_dn_cc = (7 - (3 * k_clr));
  i_ovp_up_ff = (4 + i_ovp_dn_ff);
  i_ovp_up_fc = (4 + i_ovp_dn_fc);
  i_ovp_up_cf = (4 + i_ovp_dn_cf);
  i_ovp_up_cc = (4 + i_ovp_dn_cc);
  n_source_coeff = set_n_source_coeff(isolir, l_ir_source_quad);
  two_coeff(ierr, control, n_profile, 1, (n_cloud_top - 1), i_2stream, ss_prop.phase_fnc_clr.p, ss_prop.omega_clr.p, ss_prop.tau_clr_dir.p, ss_prop.tau_clr.p, isolir, sec_0.p, sph.common.path_div.p, trans_free.p, reflect_free.p, trans_0_free_dir.p, trans_0_free.p, source_coeff_free.p, nd_profile, 1, nd_layer_clr, 1, nd_layer, nd_source_coeff);
  two_coeff(ierr, control, n_profile, n_cloud_top, n_layer, i_2stream, ss_prop.phase_fnc.sec<3>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), RG(ss_prop.phase_fnc.lbound(2), ss_prop.phase_fnc.ubound(2), 1), RG(ss_prop.phase_fnc.lbound(3), ss_prop.phase_fnc.ubound(3), 1), IX(0)).p, ss_prop.omega.sec<2>(RG(ss_prop.omega.lbound(1), ss_prop.omega.ubound(1), 1), RG(ss_prop.omega.lbound(2), ss_prop.omega.ubound(2), 1), IX(0)).p, ss_prop.tau_dir.sec<2>(RG(ss_prop.tau_dir.lbound(1), ss_prop.tau_dir.ubound(1), 1), RG(ss_prop.tau_dir.lbound(2), ss_prop.tau_dir.ubound(2), 1), IX(0)).p, ss_prop.tau.sec<2>(RG(ss_prop.tau.lbound(1), ss_prop.tau.ubound(1), 1), RG(ss_prop.tau.lbound(2), ss_prop.tau.ubound(2), 1), IX(0)).p, isolir, sec_0.p, sph.common.path_div.p, trans_free.p, reflect_free.p, trans_0_free_dir.p, trans_0_free.p, source_coeff_free.p, nd_profile, id_ct, nd_layer, 1, nd_layer, nd_source_coeff);
  if ((isolir == ip_infra_red)) {
    ir_source(n_profile, 1, n_layer, source_coeff_free.p, diff_planck.p, l_ir_source_quad, diff_planck_2.p, s_down_free.p, s_up_free.p, nd_profile, nd_layer, nd_source_coeff);
    if (l_clear) {
      { const int _e1 = n_layer;
      for (i = 1; i <= _e1; ++i) {
        { const int _e2 = n_profile;
        for (l = 1; l <= _e2; ++l) {
          s_down_clear(l, i) = s_down_free(l, i);
          s_up_clear(l, i) = s_up_free(l, i);
        } }
      } }
    }
    { const int _e3 = n_layer;
    for (i = n_cloud_top; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        s_down_free(l, i) = (w_free(l, i) * s_down_free(l, i));
        s_up_free(l, i) = (w_free(l, i) * s_up_free(l, i));
      } }
    } }
  }
  two_coeff_cloud(ierr, control, n_profile, n_cloud_top, n_layer, i_2stream, n_source_coeff, n_cloud_type, frac_cloud.p, ss_prop.phase_fnc.sec<4>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), RG(ss_prop.phase_fnc.lbound(2), ss_prop.phase_fnc.ubound(2), 1), RG(ss_prop.phase_fnc.lbound(3), ss_prop.phase_fnc.ubound(3), 1), RG(1, ss_prop.phase_fnc.ubound(4), 1)).p, ss_prop.omega.sec<3>(RG(ss_prop.omega.lbound(1), ss_prop.omega.ubound(1), 1), RG(ss_prop.omega.lbound(2), ss_prop.omega.ubound(2), 1), RG(1, ss_prop.omega.ubound(3), 1)).p, ss_prop.tau_dir.sec<3>(RG(ss_prop.tau_dir.lbound(1), ss_prop.tau_dir.ubound(1), 1), RG(ss_prop.tau_dir.lbound(2), ss_prop.tau_dir.ubound(2), 1), RG(1, ss_prop.tau_dir.ubound(3), 1)).p, ss_prop.tau.sec<3>(RG(ss_prop.tau.lbound(1), ss_prop.tau.ubound(1), 1), RG(ss_prop.tau.lbound(2), ss_prop.tau.ubound(2), 1), RG(1, ss_prop.tau.ubound(3), 1)).p, isolir, sec_0.p, sph, trans_cloud.p, reflect_cloud.p, trans_0_cloud_dir.p, trans_0_cloud.p, source_coeff_cloud.p, nd_profile, nd_layer, id_ct, nd_max_order, nd_source_coeff, nd_cloud_type);
  if ((isolir == ip_infra_red)) {
    ir_source(n_profile, n_cloud_top, n_layer, source_coeff_cloud.p, diff_planck.p, l_ir_source_quad, diff_planck_2.p, s_down_cloud.p, s_up_cloud.p, nd_profile, nd_layer, nd_source_coeff);
    { const int _e5 = n_layer;
    for (i = n_cloud_top; i <= _e5; ++i) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        s_down_cloud(l, i) = (w_cloud(l, i) * s_down_cloud(l, i));
        s_up_cloud(l, i) = (w_cloud(l, i) * s_up_cloud(l, i));
      } }
    } }
  }
  if ((isolir == ip_solar)) {
    mixed_solar_source(control, bound, n_profile, n_layer, n_cloud_top, flux_inc_direct.p, l_scale_solar, adjust_solar_ke.p, trans_0_free_dir.p, trans_0_free.p, source_coeff_free.p, &cloud_overlap(1, (id_ct - 1), i_ovp_dn_ff), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_cf), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_fc), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_cc), trans_0_cloud_dir.p, trans_0_cloud.p, source_coeff_cloud.p, flux_direct.p, flux_direct_ground_cloud.p, s_up_free.p, s_down_free.p, s_up_cloud.p, s_down_cloud.p, nd_profile, nd_layer, id_ct, nd_source_coeff);
  }
  { const auto _c7 = i_solver;
  if (_c7 == ip_solver_mix_app_scat) {
    mix_app_scat(n_profile, n_layer, n_cloud_top, trans_free.p, reflect_free.p, s_down_free.p, s_up_free.p, trans_cloud.p, reflect_cloud.p, s_down_cloud.p, s_up_cloud.p, &cloud_overlap(1, (id_ct - 1), i_ovp_dn_ff), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_cf), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_fc), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_cc), &cloud_overlap(1, (id_ct - 1), i_ovp_up_ff), &cloud_overlap(1, (id_ct - 1), i_ovp_up_fc), &cloud_overlap(1, (id_ct - 1), i_ovp_up_cf), &cloud_overlap(1, (id_ct - 1), i_ovp_up_cc), flux_inc_down.p, d_planck_flux_surface.p, diffuse_albedo.p, flux_total.p, nd_profile, nd_layer, id_ct);
  }
  else if (_c7 == ip_solver_mix_direct || _c7 == ip_solver_mix_direct_hogan) {
    if ((isolir == ip_solar)) {
      { const int _e8 = n_profile;
      for (l = 1; l <= _e8; ++l) {
        source_ground_free(l) = (((direct_albedo(l) - diffuse_albedo(l))) * ((flux_direct(l, n_layer) - flux_direct_ground_cloud(l))));
        source_ground_cloud(l) = (((direct_albedo(l) - diffuse_albedo(l))) * flux_direct_ground_cloud(l));
      } }
    } else {
      { const int _e9 = n_profile;
      for (l = 1; l <= _e9; ++l) {
        source_ground_free(l) = ((cloud_overlap(l, n_layer, i_ovp_up_ff) * ((1.0 - diffuse_albedo(l)))) * d_planck_flux_surface(l));
        source_ground_cloud(l) = ((cloud_overlap(l, n_layer, i_ovp_up_cf) * ((1.0 - diffuse_albedo(l)))) * d_planck_flux_surface(l));
      } }
    }
    if ((i_solver == ip_solver_mix_direct)) {
      solver_mix_direct(n_profile, n_layer, n_cloud_top, trans_free.p, reflect_free.p, s_down_free.p, s_up_free.p, trans_cloud.p, reflect_cloud.p, s_down_cloud.p, s_up_cloud.p, &cloud_overlap(1, (id_ct - 1), i_ovp_dn_ff), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_cf), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_fc), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_cc), &cloud_overlap(1, (id_ct - 1), i_ovp_up_ff), &cloud_overlap(1, (id_ct - 1), i_ovp_up_fc), &cloud_overlap(1, (id_ct - 1), i_ovp_up_cf), &cloud_overlap(1, (id_ct - 1), i_ovp_up_cc), flux_inc_down.p, source_ground_free.p, source_ground_cloud.p, diffuse_albedo.p, flux_total.p, nd_profile, nd_layer, id_ct);
    } else if ((i_solver == ip_solver_mix_direct_hogan)) {
      solver_mix_direct_hogan(n_profile, n_layer, n_cloud_top, trans_free.p, reflect_free.p, s_down_free.p, s_up_free.p, trans_cloud.p, reflect_cloud.p, s_down_cloud.p, s_up_cloud.p, &cloud_overlap(1, (id_ct - 1), i_ovp_dn_ff), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_cf), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_fc), &cloud_overlap(1, (id_ct - 1), i_ovp_dn_cc), &cloud_overlap(1, (id_ct - 1), i_ovp_up_ff), &cloud_overlap(1, (id_ct - 1), i_ovp_up_fc), &cloud_overlap(1, (id_ct - 1), i_ovp_up_cf), &cloud_overlap(1, (id_ct - 1), i_ovp_up_cc), flux_inc_down.p, source_ground_free.p, source_ground_cloud.p, diffuse_albedo.p, flux_total.p, nd_profile, nd_layer, id_ct);
    }
  }
  else {
    cmessage = "***Error: The solver specified is not valid here.";
    ierr = i_err_fatal;
    throw std::runtime_error("mix_column: error exit (ereport): " + ftrim(cmessage));
  }
  }
  if (l_clear) {
    column_solver(ierr, control, bound, sph.common, sph.clear, n_profile, n_layer, i_scatter_method, i_solver_clear, trans_free.p, reflect_free.p, trans_0_free_dir.p, trans_0_free.p, source_coeff_free.p, isolir, flux_inc_direct.p, flux_inc_down.p, s_down_clear.p, s_up_clear.p, diffuse_albedo.p, direct_albedo.p, d_planck_flux_surface.p, l_scale_solar, adjust_solar_ke.p, flux_direct_clear.p, flux_total_clear.p, nd_profile, nd_layer, nd_source_coeff);
  }
}

}  // namespace lfric::physics
