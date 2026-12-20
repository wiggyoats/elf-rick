// solve_band_ses (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solve_band_ses.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/mcica_sample.hpp"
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

// solve_band_ses (solve_band_ses.f90 lines 29-836)
void solve_band_ses(int& ierr, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, strbound& bound, strout& radout, int n_profile, int n_layer, double* d_mass_p, int i_angular_integration, int i_2stream, int n_order_phase, lg l_rescale, int n_order_gauss, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double& accuracy_adaptive, double& euler_factor, int i_sph_algorithm, int i_sph_mode, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, int i_scatter_method, int i_solver, int i_band, int n_gas, int* index_absorb_p, int* i_band_esft_p, double* k_esft_p, double* w_esft_p, double* k_mix_p, int n_mix_gas, double* gas_mix_ratio_p, double* gas_mix_amt_p, double* k_contm_p, lg l_continuum, int n_continuum, double* amount_continuum_p, int isolir, double* zen_0_p, double* solar_irrad_p, lg l_solar_tail_flux, strsphgeo& sph, strplanck& planck, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, lg l_tile, int n_point_tile, int n_tile, int* list_tile_p, double* rho_alb_tile_p, str_ss_prop& ss_prop, strqy* photol_p, lg l_cloud, int i_cloud, int n_cloud_top, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, lg* l_cloud_cmp_p, int* n_cloud_profile_p, int* i_cloud_profile_p, int* i_cloud_type_p, int nd_cloud_component, int i_cloud_representation, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* i_direct_p, lg& l_initial, lg* l_initial_band_p, lg* l_initial_channel_p, lg* l_initial_channel_tile_p, lg l_actinic, lg l_clear, int i_solver_clear, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_band, int nd_species, int nd_esft_term, int nd_continuum, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction, int nd_source_coeff, int nd_point_tile, int nd_tile) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_surf_alb_diff;
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_ir_gauss;
  Fa<double, 2> d_mass(d_mass_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_radiance_profile, 1, nd_sph_coeff);
  Fa<int, 2> index_absorb(index_absorb_p, 1, nd_species, 1, nd_band);
  Fa<int, 1> i_band_esft(i_band_esft_p, 1, nd_band);
  Fa<double, 4> k_esft(k_esft_p, 1, nd_profile, 1, nd_layer, 1, nd_esft_term, 1, nd_species);
  Fa<double, 2> w_esft(w_esft_p, 1, nd_esft_term, 1, nd_band);
  Fa<double, 3> k_mix(k_mix_p, 1, nd_profile, 1, nd_esft_term, 1, nd_layer);
  Fa<double, 3> gas_mix_ratio(gas_mix_ratio_p, 1, nd_profile, 1, nd_layer, 1, nd_species);
  Fa<double, 2> gas_mix_amt(gas_mix_amt_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 4> k_contm(k_contm_p, 1, nd_profile, 1, nd_esft_term, 1, nd_layer, 1, nd_continuum);
  Fa<double, 3> amount_continuum(amount_continuum_p, 1, nd_profile, 1, nd_layer, 1, nd_continuum);
  Fa<double, 1> zen_0(zen_0_p, 1, nd_profile);
  Fa<double, 2> solar_irrad(solar_irrad_p, 1, nd_profile, 1, nd_esft_term);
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
  Fa<lg, 1> l_cloud_cmp(l_cloud_cmp_p, 1, nd_cloud_component);
  Fa<int, 1> n_cloud_profile(n_cloud_profile_p, id_ct, nd_layer);
  Fa<int, 2> i_cloud_profile(i_cloud_profile_p, 1, nd_profile, id_ct, nd_layer);
  Fa<int, 1> i_cloud_type(i_cloud_type_p, 1, nd_cloud_component);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 3> direction(direction_p, 1, nd_radiance_profile, 1, nd_direction, 1, 2);
  Fa<double, 2> i_direct(i_direct_p, 1, nd_radiance_profile, 0, nd_layer);
  Fa<lg, 1> l_initial_band(l_initial_band_p, 1, nd_band);
  Fa<lg, 1> l_initial_channel(l_initial_channel_p, 1, dimen.nd_channel);
  Fa<lg, 1> l_initial_channel_tile(l_initial_channel_tile_p, 1, dimen.nd_channel);
  constexpr int n_k_term_inner_dummy = 1;
  constexpr int nd_k_term_inner_dummy = 1;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLVE_BAND_SES";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ig = uninit_value<int>();
  [[maybe_unused]] int iex = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> iex_minor; iex_minor.allocate(1, nd_species);
  [[maybe_unused]] Fal<double, 2> k_gas_abs; k_gas_abs.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> d_planck_flux_surface; d_planck_flux_surface.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_direct; flux_inc_direct.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_down; flux_inc_down.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> dummy_ke; dummy_ke.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_direct_part; flux_direct_part.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 1> flux_direct_ground_part; flux_direct_ground_part.allocate(1, nd_flux_profile);
  [[maybe_unused]] Fal<double, 2> flux_total_part; flux_total_part.allocate(1, nd_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> actinic_flux_part; actinic_flux_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_direct_clear_part; flux_direct_clear_part.allocate(1, nd_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_total_clear_part; flux_total_clear_part.allocate(1, nd_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> actinic_flux_clear_part; actinic_flux_clear_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> i_direct_part; i_direct_part.allocate(1, nd_radiance_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 3> radiance_part; radiance_part.allocate(1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  [[maybe_unused]] Fal<double, 2> photolysis_part; photolysis_part.allocate(1, nd_j_profile, 1, nd_viewing_level);
  [[maybe_unused]] double weight_incr = uninit_value<double>();
  [[maybe_unused]] double weight_blue_incr = uninit_value<double>();
  [[maybe_unused]] double weight_sub_band_incr = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> contrib_funci_part; contrib_funci_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> contrib_funcf_part; contrib_funcf_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((isolir == ip_solar)) {
    { const int _e1 = n_profile;
    for (l = 1; l <= _e1; ++l) {
      d_planck_flux_surface(l) = 0.0e+00;
    } }
  } else if ((isolir == ip_infra_red)) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      flux_inc_direct(l) = 0.0e+00;
      d_planck_flux_surface(l) = (((1.0e+00 - rho_alb(l, ip_surf_alb_diff))) * ((planck.flux_ground(l) - planck.flux(l, n_layer))));
    } }
  }
  { const int _e3 = i_band_esft(i_band);
  for (iex = 1; iex <= _e3; ++iex) {
    if ((isolir == ip_solar)) {
      if (control.l_spherical_solar) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          flux_inc_down(l) = 0.0e+00;
          flux_inc_direct(l) = 0.0e+00;
        } }
      } else {
        { const int _e5 = n_profile;
        for (l = 1; l <= _e5; ++l) {
          flux_inc_down(l) = (solar_irrad(l, iex) / zen_0(l));
          flux_inc_direct(l) = flux_inc_down(l);
        } }
      }
    } else if ((isolir == ip_infra_red)) {
      if (l_solar_tail_flux) {
        {
          const auto _l17 = fview(flux_inc_down.sec<1>(RG(1, n_profile, 1)));
          const auto _v13 = fview(zen_0.sec<1>(RG(1, n_profile, 1)));
          const auto _v14 = fview(solar_irrad.sec<1>(RG(1, n_profile, 1), IX(iex)));
          const auto _v15 = fview(zen_0.sec<1>(RG(1, n_profile, 1)));
          const auto _v16 = fview(planck.flux.sec<1>(RG(1, n_profile, 1), IX(0)));
          for (int _i6 = 1; _i6 <= _l17.ext[0]; ++_i6)
            if (((_v13.at(_i6) > std::numeric_limits<double>::epsilon()))) _l17.at(_i6) = ((_v14.at(_i6) / _v15.at(_i6)) - _v16.at(_i6));
        }
        {
          const auto _l27 = fview(flux_inc_down.sec<1>(RG(1, n_profile, 1)));
          const auto _v25 = fview(zen_0.sec<1>(RG(1, n_profile, 1)));
          const auto _v26 = fview(planck.flux.sec<1>(RG(1, n_profile, 1), IX(0)));
          for (int _i18 = 1; _i18 <= _l27.ext[0]; ++_i18)
            if ((true) && !((_v25.at(_i18) > std::numeric_limits<double>::epsilon()))) _l27.at(_i18) = (-_v26.at(_i18));
        }
      } else {
        { const int _e28 = n_profile;
        for (l = 1; l <= _e28; ++l) {
          flux_inc_down(l) = (-planck.flux(l, 0));
        } }
      }
    }
    {
      const auto _l36 = fview(k_gas_abs);
      for (int _i30 = 1; _i30 <= _l36.ext[1]; ++_i30)
        for (int _i29 = 1; _i29 <= _l36.ext[0]; ++_i29)
          _l36.at(_i29, _i30) = 0.0;
    }
    { const int _e37 = n_gas;
    for (ig = 1; ig <= _e37; ++ig) {
      { const int _e38 = n_layer;
      for (j = 1; j <= _e38; ++j) {
        { const int _e39 = n_profile;
        for (l = 1; l <= _e39; ++l) {
          k_gas_abs(l, j) = (k_gas_abs(l, j) + (k_esft(l, j, iex, ig) * gas_mix_ratio(l, j, index_absorb(ig, i_band))));
        } }
      } }
    } }
    if (l_continuum) {
      { const int _e40 = n_continuum;
      for (ic = 1; ic <= _e40; ++ic) {
        { const int _e41 = n_layer;
        for (j = 1; j <= _e41; ++j) {
          { const int _e42 = n_profile;
          for (l = 1; l <= _e42; ++l) {
            k_gas_abs(l, j) = (k_gas_abs(l, j) + (k_contm(l, iex, j, ic) * amount_continuum(l, j, ic)));
          } }
        } }
      } }
    }
    if ((n_mix_gas != 0)) {
      { const int _e43 = n_layer;
      for (j = 1; j <= _e43; ++j) {
        { const int _e44 = n_profile;
        for (l = 1; l <= _e44; ++l) {
          k_gas_abs(l, j) = (k_gas_abs(l, j) + (k_mix(l, iex, j) * gas_mix_amt(l, j)));
        } }
      } }
    }
    if ((i_cloud == ip_cloud_mcica)) {
      mcica_sample(ierr, control, dimen, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, k_gas_abs.p, false, dummy_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, l_cloud_cmp.p, n_cloud_profile.p, i_cloud_profile.p, i_cloud_type.p, nd_cloud_component, iex, i_band, i_cloud_representation, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_part.p, flux_total_part.p, l_actinic, actinic_flux_part.p, i_solver_clear, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff);
    } else {
      monochromatic_radiance(ierr, control, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, n_k_term_inner_dummy, k_gas_abs.p, false, dummy_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, i_direct_part.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, iex, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_part.p, flux_total_part.p, l_actinic, actinic_flux_part.p, radiance_part.p, photolysis_part.p, l_clear, i_solver_clear, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff, nd_k_term_inner_dummy);
    }
    weight_incr = (control.weight_band(i_band) * w_esft(iex, i_band));
    weight_sub_band_incr = control.weight_band(i_band);
    {
      const auto _l52 = fview(iex_minor);
      for (int _i45 = 1; _i45 <= _l52.ext[0]; ++_i45)
        _l52.at(_i45) = 0;
    }
    if (control.l_blue_flux_surf) weight_blue_incr = (spectrum.solar.weight_blue(i_band) * w_esft(iex, i_band));
    augment_radiance(control, spectrum, atm, bound, radout, i_band, iex, iex_minor.p, n_profile, n_layer, n_viewing_level, n_direction, l_clear, l_initial, l_initial_band.p, l_initial_channel.p, weight_incr, weight_blue_incr, weight_sub_band_incr, i_direct.p, flux_direct_part.p, flux_total_part.p, actinic_flux_part.p, i_direct_part.p, radiance_part.p, photolysis_part.p, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, k_esft.p, photol.p, sph, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, dimen.nd_channel, nd_species, nd_esft_term);
    if (l_tile) {
      if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
        if (control.l_spherical_solar) {
          { const int _e53 = n_profile;
          for (l = 1; l <= _e53; ++l) {
            flux_direct_ground_part(l) = sph.allsky.flux_direct(l, (n_layer + 1));
          } }
        } else {
          { const int _e54 = n_profile;
          for (l = 1; l <= _e54; ++l) {
            flux_direct_ground_part(l) = flux_direct_part(l, n_layer);
          } }
        }
      }
      augment_tiled_radiance(control, spectrum, radout, i_band, iex, iex_minor.p, n_point_tile, n_tile, list_tile.p, l_initial_channel_tile.p, weight_incr, weight_blue_incr, weight_sub_band_incr, rho_alb_tile.p, flux_direct_ground_part.p, &flux_total_part(1, ((2 * n_layer) + 2)), planck.flux_tile.p, planck.flux.sec<1>(RG(planck.flux.lbound(1), planck.flux.ubound(1), 1), IX(n_layer)).p, nd_flux_profile, nd_point_tile, nd_tile, nd_brdf_basis_fnc, dimen.nd_channel, nd_species);
    }
  } }
}

}  // namespace lfric::physics
