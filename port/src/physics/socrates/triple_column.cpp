// triple_column (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/triple_column.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/set_n_source_coeff.hpp"
#include "physics/socrates/two_coeff_region.hpp"
#include "physics/socrates/two_coeff_region_fast_lw.hpp"
#include "physics/socrates/ir_source.hpp"
#include "physics/socrates/triple_solar_source.hpp"
#include "physics/socrates/solver_triple.hpp"
#include "physics/socrates/solver_triple_hogan.hpp"
#include "physics/socrates/solver_triple_app_scat.hpp"
#include "physics/socrates/column_solver.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// triple_column (triple_column.f90 lines 32-583)
void triple_column(int& ierr, strctrl& control, strbound& bound, int n_profile, int n_layer, int i_2stream, int i_solver, int i_scatter_method, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* flux_inc_direct_p, double* sec_0_p, double* diffuse_albedo_p, double* direct_albedo_p, double* d_planck_flux_surface_p, strsphgeo& sph, str_ss_prop& ss_prop, int n_cloud_top, int n_cloud_type, double* frac_cloud_p, int n_region, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* w_cloud_p, double* cloud_overlap_p, double* flux_direct_p, double* flux_total_p, lg l_clear, int i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_max_order, int nd_source_coeff, int nd_cloud_type, int nd_region, int nd_overlap_coeff) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_scatter_full;
  using rad_pcf::ip_scatter_approx;
  using rad_pcf::ip_no_scatter_abs;
  using rad_pcf::ip_no_scatter_ext;
  using rad_pcf::ip_region_clear;
  using rad_pcf::ip_region_strat;
  using rad_pcf::ip_region_conv;
  using rad_pcf::ip_solver_triple;
  using rad_pcf::ip_solver_triple_hogan;
  using rad_pcf::ip_solver_triple_app_scat;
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
  Fa<int, 1> i_region_cloud(i_region_cloud_p, 1, nd_cloud_type);
  Fa<double, 3> frac_region(frac_region_p, 1, nd_profile, id_ct, nd_layer, 1, nd_region);
  Fa<double, 2> w_free(w_free_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 2> w_cloud(w_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> cloud_overlap(cloud_overlap_p, 1, nd_profile, (id_ct - 1), nd_layer, 1, nd_overlap_coeff);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> flux_direct_clear(flux_direct_clear_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total_clear(flux_total_clear_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TRIPLE_COLUMN";
  [[maybe_unused]] int n_source_coeff = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int n_top = uninit_value<int>();
  [[maybe_unused]] Fal<double, 3> trans; trans.allocate(1, nd_profile, 1, nd_layer, 1, nd_region);
  [[maybe_unused]] Fal<double, 3> reflect; reflect.allocate(1, nd_profile, 1, nd_layer, 1, nd_region);
  [[maybe_unused]] Fal<double, 3> trans_0; trans_0.allocate(1, nd_profile, 1, nd_layer, 1, nd_region);
  [[maybe_unused]] Fal<double, 3> trans_0_dir; trans_0_dir.allocate(1, nd_profile, 1, nd_layer, 1, nd_region);
  [[maybe_unused]] Fal<double, 4> source_coeff; source_coeff.allocate(1, nd_profile, 1, nd_layer, 1, nd_source_coeff, 1, nd_region);
  [[maybe_unused]] Fal<double, 3> s_down; s_down.allocate(1, nd_profile, 1, nd_layer, 1, nd_region);
  [[maybe_unused]] Fal<double, 3> s_up; s_up.allocate(1, nd_profile, 1, nd_layer, 1, nd_region);
  [[maybe_unused]] Fal<double, 2> s_down_clear; s_down_clear.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> s_up_clear; s_up_clear.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> source_flux_ground; source_flux_ground.allocate(1, nd_profile, 1, nd_region);
  [[maybe_unused]] Fal<double, 2> flux_direct_ground; flux_direct_ground.allocate(1, nd_profile, 1, nd_region);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  n_source_coeff = set_n_source_coeff(isolir, l_ir_source_quad);
  if ((((i_scatter_method == ip_scatter_full)) || ((i_scatter_method == ip_scatter_approx)))) {
    two_coeff_region(ierr, control, n_profile, n_layer, n_cloud_top, i_2stream, n_source_coeff, n_cloud_type, frac_cloud.p, n_region, i_region_cloud.p, frac_region.p, ss_prop.phase_fnc_clr.p, ss_prop.omega_clr.p, ss_prop.tau_clr_dir.p, ss_prop.tau_clr.p, ss_prop.phase_fnc.p, ss_prop.omega.p, ss_prop.tau_dir.p, ss_prop.tau.p, isolir, sec_0.p, sph, trans.p, reflect.p, trans_0_dir.p, trans_0.p, source_coeff.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_max_order, nd_source_coeff, nd_cloud_type, nd_region);
  } else if ((((i_scatter_method == ip_no_scatter_abs)) || ((i_scatter_method == ip_no_scatter_ext)))) {
    two_coeff_region_fast_lw(ierr, n_profile, n_layer, n_cloud_top, l_ir_source_quad, n_source_coeff, n_cloud_type, frac_cloud.p, n_region, i_region_cloud.p, frac_region.p, ss_prop.tau_clr.p, ss_prop.tau.p, isolir, trans.p, reflect.p, source_coeff.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_source_coeff, nd_cloud_type, nd_region);
  }
  if ((isolir == ip_infra_red)) {
    { const int _e1 = n_region;
    for (k = 1; k <= _e1; ++k) {
      if ((k == ip_region_clear)) {
        n_top = 1;
      } else {
        n_top = n_cloud_top;
      }
      ir_source(n_profile, n_top, n_layer, &source_coeff(1, 1, 1, k), diff_planck.p, l_ir_source_quad, diff_planck_2.p, &s_down(1, 1, k), &s_up(1, 1, k), nd_profile, nd_layer, nd_source_coeff);
    } }
    if (l_clear) {
      { const int _e2 = n_layer;
      for (i = 1; i <= _e2; ++i) {
        { const int _e3 = n_profile;
        for (l = 1; l <= _e3; ++l) {
          s_down_clear(l, i) = s_down(l, i, ip_region_clear);
          s_up_clear(l, i) = s_up(l, i, ip_region_clear);
        } }
      } }
    }
    { const int _e4 = n_layer;
    for (i = n_cloud_top; i <= _e4; ++i) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        s_down(l, i, ip_region_clear) = (w_free(l, i) * s_down(l, i, ip_region_clear));
        s_up(l, i, ip_region_clear) = (w_free(l, i) * s_up(l, i, ip_region_clear));
        s_down(l, i, ip_region_strat) = ((w_cloud(l, i) * frac_region(l, i, ip_region_strat)) * s_down(l, i, ip_region_strat));
        s_up(l, i, ip_region_strat) = ((w_cloud(l, i) * frac_region(l, i, ip_region_strat)) * s_up(l, i, ip_region_strat));
        s_down(l, i, ip_region_conv) = ((w_cloud(l, i) * frac_region(l, i, ip_region_conv)) * s_down(l, i, ip_region_conv));
        s_up(l, i, ip_region_conv) = ((w_cloud(l, i) * frac_region(l, i, ip_region_conv)) * s_up(l, i, ip_region_conv));
      } }
    } }
  }
  if ((isolir == ip_solar)) {
    triple_solar_source(control, bound, n_profile, n_layer, n_cloud_top, n_region, flux_inc_direct.p, l_scale_solar, adjust_solar_ke.p, trans_0_dir.p, trans_0.p, source_coeff.p, &cloud_overlap(1, (id_ct - 1), 1), &cloud_overlap(1, (id_ct - 1), 2), &cloud_overlap(1, (id_ct - 1), 3), &cloud_overlap(1, (id_ct - 1), 4), &cloud_overlap(1, (id_ct - 1), 5), &cloud_overlap(1, (id_ct - 1), 6), &cloud_overlap(1, (id_ct - 1), 7), &cloud_overlap(1, (id_ct - 1), 8), &cloud_overlap(1, (id_ct - 1), 9), flux_direct.p, flux_direct_ground.p, s_up.p, s_down.p, nd_profile, nd_layer, id_ct, nd_source_coeff, nd_region);
  }
  if ((isolir == ip_solar)) {
    { const int _e6 = n_profile;
    for (l = 1; l <= _e6; ++l) {
      source_flux_ground(l, ip_region_clear) = (((direct_albedo(l) - diffuse_albedo(l))) * flux_direct_ground(l, ip_region_clear));
      source_flux_ground(l, ip_region_strat) = (((direct_albedo(l) - diffuse_albedo(l))) * flux_direct_ground(l, ip_region_strat));
      source_flux_ground(l, ip_region_conv) = (((direct_albedo(l) - diffuse_albedo(l))) * flux_direct_ground(l, ip_region_conv));
    } }
  } else {
    { const int _e7 = n_profile;
    for (l = 1; l <= _e7; ++l) {
      source_flux_ground(l, ip_region_clear) = ((cloud_overlap(l, n_layer, 10) * ((1.0e+00 - diffuse_albedo(l)))) * d_planck_flux_surface(l));
      source_flux_ground(l, ip_region_strat) = ((cloud_overlap(l, n_layer, 13) * ((1.0e+00 - diffuse_albedo(l)))) * d_planck_flux_surface(l));
      source_flux_ground(l, ip_region_conv) = ((cloud_overlap(l, n_layer, 16) * ((1.0e+00 - diffuse_albedo(l)))) * d_planck_flux_surface(l));
    } }
  }
  { const auto _c8 = i_solver;
  if (_c8 == ip_solver_triple) {
    solver_triple(n_profile, n_layer, n_cloud_top, &trans(1, 1, ip_region_clear), &reflect(1, 1, ip_region_clear), &s_down(1, 1, ip_region_clear), &s_up(1, 1, ip_region_clear), &trans(1, 1, ip_region_strat), &reflect(1, 1, ip_region_strat), &s_down(1, 1, ip_region_strat), &s_up(1, 1, ip_region_strat), &trans(1, 1, ip_region_conv), &reflect(1, 1, ip_region_conv), &s_down(1, 1, ip_region_conv), &s_up(1, 1, ip_region_conv), &cloud_overlap(1, (id_ct - 1), 1), &cloud_overlap(1, (id_ct - 1), 2), &cloud_overlap(1, (id_ct - 1), 3), &cloud_overlap(1, (id_ct - 1), 4), &cloud_overlap(1, (id_ct - 1), 5), &cloud_overlap(1, (id_ct - 1), 6), &cloud_overlap(1, (id_ct - 1), 7), &cloud_overlap(1, (id_ct - 1), 8), &cloud_overlap(1, (id_ct - 1), 9), &cloud_overlap(1, (id_ct - 1), 10), &cloud_overlap(1, (id_ct - 1), 11), &cloud_overlap(1, (id_ct - 1), 12), &cloud_overlap(1, (id_ct - 1), 13), &cloud_overlap(1, (id_ct - 1), 14), &cloud_overlap(1, (id_ct - 1), 15), &cloud_overlap(1, (id_ct - 1), 16), &cloud_overlap(1, (id_ct - 1), 17), &cloud_overlap(1, (id_ct - 1), 18), flux_inc_down.p, &source_flux_ground(1, ip_region_clear), &source_flux_ground(1, ip_region_strat), &source_flux_ground(1, ip_region_conv), diffuse_albedo.p, flux_total.p, nd_profile, nd_layer, id_ct);
  }
  else if (_c8 == ip_solver_triple_hogan) {
    solver_triple_hogan(n_profile, n_layer, n_cloud_top, &trans(1, 1, ip_region_clear), &reflect(1, 1, ip_region_clear), &s_down(1, 1, ip_region_clear), &s_up(1, 1, ip_region_clear), &trans(1, 1, ip_region_strat), &reflect(1, 1, ip_region_strat), &s_down(1, 1, ip_region_strat), &s_up(1, 1, ip_region_strat), &trans(1, 1, ip_region_conv), &reflect(1, 1, ip_region_conv), &s_down(1, 1, ip_region_conv), &s_up(1, 1, ip_region_conv), &cloud_overlap(1, (id_ct - 1), 1), &cloud_overlap(1, (id_ct - 1), 2), &cloud_overlap(1, (id_ct - 1), 3), &cloud_overlap(1, (id_ct - 1), 4), &cloud_overlap(1, (id_ct - 1), 5), &cloud_overlap(1, (id_ct - 1), 6), &cloud_overlap(1, (id_ct - 1), 7), &cloud_overlap(1, (id_ct - 1), 8), &cloud_overlap(1, (id_ct - 1), 9), &cloud_overlap(1, (id_ct - 1), 10), &cloud_overlap(1, (id_ct - 1), 11), &cloud_overlap(1, (id_ct - 1), 12), &cloud_overlap(1, (id_ct - 1), 13), &cloud_overlap(1, (id_ct - 1), 14), &cloud_overlap(1, (id_ct - 1), 15), &cloud_overlap(1, (id_ct - 1), 16), &cloud_overlap(1, (id_ct - 1), 17), &cloud_overlap(1, (id_ct - 1), 18), flux_inc_down.p, &source_flux_ground(1, ip_region_clear), &source_flux_ground(1, ip_region_strat), &source_flux_ground(1, ip_region_conv), diffuse_albedo.p, flux_total.p, nd_profile, nd_layer, id_ct);
  }
  else if (_c8 == ip_solver_triple_app_scat) {
    solver_triple_app_scat(n_profile, n_layer, n_cloud_top, &trans(1, 1, ip_region_clear), &reflect(1, 1, ip_region_clear), &s_down(1, 1, ip_region_clear), &s_up(1, 1, ip_region_clear), &trans(1, 1, ip_region_strat), &reflect(1, 1, ip_region_strat), &s_down(1, 1, ip_region_strat), &s_up(1, 1, ip_region_strat), &trans(1, 1, ip_region_conv), &reflect(1, 1, ip_region_conv), &s_down(1, 1, ip_region_conv), &s_up(1, 1, ip_region_conv), &cloud_overlap(1, (id_ct - 1), 1), &cloud_overlap(1, (id_ct - 1), 2), &cloud_overlap(1, (id_ct - 1), 3), &cloud_overlap(1, (id_ct - 1), 4), &cloud_overlap(1, (id_ct - 1), 5), &cloud_overlap(1, (id_ct - 1), 6), &cloud_overlap(1, (id_ct - 1), 7), &cloud_overlap(1, (id_ct - 1), 8), &cloud_overlap(1, (id_ct - 1), 9), &cloud_overlap(1, (id_ct - 1), 10), &cloud_overlap(1, (id_ct - 1), 11), &cloud_overlap(1, (id_ct - 1), 12), &cloud_overlap(1, (id_ct - 1), 13), &cloud_overlap(1, (id_ct - 1), 14), &cloud_overlap(1, (id_ct - 1), 15), &cloud_overlap(1, (id_ct - 1), 16), &cloud_overlap(1, (id_ct - 1), 17), &cloud_overlap(1, (id_ct - 1), 18), flux_inc_down.p, &source_flux_ground(1, ip_region_clear), &source_flux_ground(1, ip_region_strat), &source_flux_ground(1, ip_region_conv), diffuse_albedo.p, flux_total.p, nd_profile, nd_layer, id_ct);
  }
  else {
    cmessage = "***Error: The solver specified is not valid here.";
    ierr = i_err_fatal;
    throw std::runtime_error("triple_column: error exit (ereport): " + ftrim(cmessage));
  }
  }
  if (l_clear) {
    column_solver(ierr, control, bound, sph.common, sph.clear, n_profile, n_layer, i_scatter_method, i_solver_clear, &trans(1, 1, ip_region_clear), &reflect(1, 1, ip_region_clear), &trans_0_dir(1, 1, ip_region_clear), &trans_0(1, 1, ip_region_clear), &source_coeff(1, 1, 1, ip_region_clear), isolir, flux_inc_direct.p, flux_inc_down.p, s_down_clear.p, s_up_clear.p, diffuse_albedo.p, direct_albedo.p, d_planck_flux_surface.p, l_scale_solar, adjust_solar_ke.p, flux_direct_clear.p, flux_total_clear.p, nd_profile, nd_layer, nd_source_coeff);
  }
}

}  // namespace lfric::physics
