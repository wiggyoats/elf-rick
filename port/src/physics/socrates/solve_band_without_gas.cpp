// solve_band_without_gas (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solve_band_without_gas.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/monochromatic_radiance.hpp"
#include "physics/socrates/augment_radiance.hpp"
#include "physics/socrates/augment_tiled_radiance.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_qy.hpp"
#include "physics/socrates/def_spectrum.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// solve_band_without_gas (solve_band_without_gas.f90 lines 29-662)
void solve_band_without_gas(int& ierr, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, strbound& bound, strout& radout, int i_band, int n_profile, int n_layer, double* d_mass_p, int i_angular_integration, int i_2stream, int n_order_phase, lg l_rescale, int n_order_gauss, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double& accuracy_adaptive, double& euler_factor, int i_sph_algorithm, int i_sph_mode, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, int i_scatter_method_band, int i_solver, int isolir, double* zen_0_p, double* solar_irrad_p, strsphgeo& sph, strplanck& planck, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, lg l_tile, int n_point_tile, int n_tile, int* list_tile_p, double* rho_alb_tile_p, str_ss_prop& ss_prop, strqy* photol_p, lg l_cloud, int i_cloud, int n_cloud_top, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* i_direct_p, lg& l_initial, lg* l_initial_band_p, lg* l_initial_channel_p, lg* l_initial_channel_tile_p, lg l_actinic, lg l_clear, int i_solver_clear, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction, int nd_source_coeff, int nd_point_tile, int nd_tile) {
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_scatter_hybrid;
  using rad_pcf::ip_scatter_full;
  Fa<double, 2> d_mass(d_mass_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_radiance_profile, 1, nd_sph_coeff);
  Fa<double, 1> zen_0(zen_0_p, 1, nd_profile);
  Fa<double, 1> solar_irrad(solar_irrad_p, 1, nd_profile);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, nd_brdf_basis_fnc);
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 3> brdf_sol(brdf_sol_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 3> brdf_hemi(brdf_hemi_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<int, 1> list_tile(list_tile_p, 1, nd_point_tile);
  Fa<double, 3> rho_alb_tile(rho_alb_tile_p, 1, nd_point_tile, 1, nd_brdf_basis_fnc, 1, nd_tile);
  Fa<strqy, 1> photol(photol_p, 1, spectrum.photol.n_pathway);
  Fa<int, 1> i_region_cloud(i_region_cloud_p, 1, nd_cloud_type);
  Fa<double, 3> frac_region(frac_region_p, 1, nd_profile, id_ct, nd_layer, 1, nd_region);
  Fa<double, 2> w_free(w_free_p, 1, nd_profile, id_ct, nd_layer);
  Fa<double, 3> cloud_overlap(cloud_overlap_p, 1, nd_profile, (id_ct - 1), nd_layer, 1, nd_overlap_coeff);
  Fa<int, 1> n_column_slv(n_column_slv_p, 1, nd_profile);
  Fa<int, 2> list_column_slv(list_column_slv_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_lyr_chn(i_clm_lyr_chn_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_cld_typ(i_clm_cld_typ_p, 1, nd_profile, 1, nd_column);
  Fa<double, 2> area_column(area_column_p, 1, nd_profile, 1, nd_column);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 3> direction(direction_p, 1, nd_radiance_profile, 1, nd_direction, 1, 2);
  Fa<double, 2> i_direct(i_direct_p, 1, nd_radiance_profile, 0, nd_layer);
  Fa<lg, 1> l_initial_band(l_initial_band_p, 1, spectrum.dim.nd_band);
  Fa<lg, 1> l_initial_channel(l_initial_channel_p, 1, dimen.nd_channel);
  Fa<lg, 1> l_initial_channel_tile(l_initial_channel_tile_p, 1, dimen.nd_channel);
  constexpr int n_k_term_inner_dummy = 1;
  constexpr int nd_k_term_inner_dummy = 1;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLVE_BAND_WITHOUT_GAS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int iex = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> iex_minor; iex_minor.allocate(1, 1);
  [[maybe_unused]] int i_scatter_method = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> flux_inc_direct; flux_inc_direct.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_down; flux_inc_down.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> d_planck_flux_surface; d_planck_flux_surface.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> k_null; k_null.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> dummy_ke; dummy_ke.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_direct_band; flux_direct_band.allocate(1, nd_flux_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 1> flux_direct_ground_band; flux_direct_ground_band.allocate(1, nd_flux_profile);
  [[maybe_unused]] Fal<double, 2> flux_total_band; flux_total_band.allocate(1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> actinic_flux_band; actinic_flux_band.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_direct_clear_band; flux_direct_clear_band.allocate(1, nd_flux_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_total_clear_band; flux_total_clear_band.allocate(1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> actinic_flux_clear_band; actinic_flux_clear_band.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> i_direct_band; i_direct_band.allocate(1, nd_radiance_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 3> radiance_band; radiance_band.allocate(1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  [[maybe_unused]] Fal<double, 2> photolysis_band; photolysis_band.allocate(1, nd_j_profile, 1, nd_viewing_level);
  [[maybe_unused]] double weight_incr = uninit_value<double>();
  [[maybe_unused]] double weight_blue_incr = uninit_value<double>();
  [[maybe_unused]] double weight_sub_band_incr = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> contrib_funci_part; contrib_funci_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> contrib_funcf_part; contrib_funcf_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
    if ((isolir == ip_solar)) {
      if (control.l_spherical_solar) {
        { const int _e1 = n_profile;
        for (l = 1; l <= _e1; ++l) {
          d_planck_flux_surface(l) = 0.0e+00;
          flux_inc_down(l) = 0.0e+00;
          flux_inc_direct(l) = 0.0e+00;
        } }
      } else {
        { const int _e2 = n_profile;
        for (l = 1; l <= _e2; ++l) {
          d_planck_flux_surface(l) = 0.0e+00;
          flux_inc_down(l) = (solar_irrad(l) / zen_0(l));
          flux_inc_direct(l) = (solar_irrad(l) / zen_0(l));
        } }
      }
    } else if ((isolir == ip_infra_red)) {
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        flux_inc_direct(l) = 0.0e+00;
        flux_direct_band(l, n_layer) = 0.0e+00;
        flux_inc_down(l) = (-planck.flux(l, 0));
        d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
      } }
      if (l_clear) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          flux_direct_clear_band(l, n_layer) = 0.0e+00;
        } }
      }
    }
  } else if ((i_angular_integration == ip_spherical_harmonic)) {
    if ((isolir == ip_solar)) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        i_direct_band(l, 0) = solar_irrad(l);
        flux_inc_down(l) = 0.0e+00;
      } }
    } else {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        flux_inc_down(l) = (-planck.flux(l, 0));
        d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
      } }
    }
  }
  { const int _e7 = n_layer;
  for (i = 1; i <= _e7; ++i) {
    { const int _e8 = n_profile;
    for (l = 1; l <= _e8; ++l) {
      k_null(l, i) = 0.0e+00;
    } }
  } }
  if ((i_scatter_method_band == ip_scatter_hybrid)) {
    i_scatter_method = ip_scatter_full;
  } else {
    i_scatter_method = i_scatter_method_band;
  }
  monochromatic_radiance(ierr, control, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, n_k_term_inner_dummy, k_null.p, false, dummy_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, i_direct_band.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, 1, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_band.p, flux_total_band.p, l_actinic, actinic_flux_band.p, radiance_band.p, photolysis_band.p, l_clear, i_solver_clear, flux_direct_clear_band.p, flux_total_clear_band.p, actinic_flux_clear_band.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff, nd_k_term_inner_dummy);
  weight_incr = control.weight_band(i_band);
  weight_sub_band_incr = control.weight_band(i_band);
  if (control.l_blue_flux_surf) weight_blue_incr = spectrum.solar.weight_blue(i_band);
  iex = 0;
  {
    const auto _l16 = fview(iex_minor);
    for (int _i9 = 1; _i9 <= _l16.ext[0]; ++_i9)
      _l16.at(_i9) = 0;
  }
  augment_radiance(control, spectrum, atm, bound, radout, i_band, iex, iex_minor.p, n_profile, n_layer, n_viewing_level, n_direction, l_clear, l_initial, l_initial_band.p, l_initial_channel.p, weight_incr, weight_blue_incr, weight_sub_band_incr, i_direct.p, flux_direct_band.p, flux_total_band.p, actinic_flux_band.p, i_direct_band.p, radiance_band.p, photolysis_band.p, flux_direct_clear_band.p, flux_total_clear_band.p, actinic_flux_clear_band.p, k_null.p, photol.p, sph, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, dimen.nd_channel, 1, 1);
  if (l_tile) {
    if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
      if (control.l_spherical_solar) {
        { const int _e17 = n_profile;
        for (l = 1; l <= _e17; ++l) {
          flux_direct_ground_band(l) = sph.allsky.flux_direct(l, (n_layer + 1));
        } }
      } else {
        { const int _e18 = n_profile;
        for (l = 1; l <= _e18; ++l) {
          flux_direct_ground_band(l) = flux_direct_band(l, n_layer);
        } }
      }
    }
    augment_tiled_radiance(control, spectrum, radout, i_band, iex, iex_minor.p, n_point_tile, n_tile, list_tile.p, l_initial_channel_tile.p, weight_incr, weight_blue_incr, weight_sub_band_incr, rho_alb_tile.p, flux_direct_ground_band.p, &flux_total_band(1, ((2 * n_layer) + 2)), planck.flux_tile.p, planck.flux.sec<1>(RG(planck.flux.lbound(1), planck.flux.ubound(1), 1), IX(n_layer)).p, nd_flux_profile, nd_point_tile, nd_tile, nd_brdf_basis_fnc, dimen.nd_channel, 1);
  }
}

}  // namespace lfric::physics
