// solve_band_random_overlap_resort_rebin (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solve_band_random_overlap_resort_rebin.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/calc_gauss_weight_90.hpp"
#include "physics/socrates/quicksort.hpp"
#include "physics/socrates/rebin_esft_terms.hpp"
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

// solve_band_random_overlap_resort_rebin (solve_band_random_overlap_resort_rebin.f90 lines 33-855)
void solve_band_random_overlap_resort_rebin(int& ierr, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, strbound& bound, strout& radout, int i_band, int n_profile, int n_layer, double* d_mass_p, int i_angular_integration, int i_2stream, int n_order_phase, lg l_rescale, int n_order_gauss, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double& accuracy_adaptive, double& euler_factor, int i_sph_algorithm, int i_sph_mode, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, int i_scatter_method, int i_solver, int n_esft_red_in, double gpnt_split, int n_abs, int* index_abs_p, int* n_abs_esft_p, double* k_abs_layer_p, double* w_abs_esft_p, int isolir, double* zen_0_p, double* solar_irrad_p, strsphgeo& sph, strplanck& planck, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, lg l_tile, int n_point_tile, int n_tile, int* list_tile_p, double* rho_alb_tile_p, str_ss_prop& ss_prop, strqy* photol_p, lg l_cloud, int i_cloud, int n_cloud_top, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* i_direct_p, lg& l_initial, lg* l_initial_band_p, lg* l_initial_channel_p, lg* l_initial_channel_tile_p, lg l_actinic, lg l_clear, int i_solver_clear, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_abs, int nd_esft_term, int nd_esft_max, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction, int nd_source_coeff, int nd_point_tile, int nd_tile) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_ir_gauss;
  Fa<double, 2> d_mass(d_mass_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_radiance_profile, 1, nd_sph_coeff);
  Fa<int, 1> index_abs(index_abs_p, 1, nd_abs);
  Fa<int, 1> n_abs_esft(n_abs_esft_p, 1, nd_abs);
  Fa<double, 4> k_abs_layer(k_abs_layer_p, 1, nd_profile, 1, nd_layer, 1, nd_esft_term, 1, nd_abs);
  Fa<double, 2> w_abs_esft(w_abs_esft_p, 1, nd_esft_term, 1, nd_abs);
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
  const std::string routinename = "SOLVE_BAND_RANDOM_OVERLAP_RESORT_REBIN";
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i_profile = uninit_value<int>();
  [[maybe_unused]] int i_layer = uninit_value<int>();
  [[maybe_unused]] int i_abs_band = uninit_value<int>();
  [[maybe_unused]] int iex = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> iex_minor; iex_minor.allocate(1, nd_abs);
  [[maybe_unused]] int i_band_esft_mix = uninit_value<int>();
  [[maybe_unused]] int i_band_esft_mix_red = uninit_value<int>();
  [[maybe_unused]] int iex_mix = uninit_value<int>();
  [[maybe_unused]] int iex_mix_red = uninit_value<int>();
  [[maybe_unused]] int n_esft_red = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> k_gas_abs; k_gas_abs.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> d_planck_flux_surface; d_planck_flux_surface.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_direct; flux_inc_direct.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_down; flux_inc_down.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> dummy_ke; dummy_ke.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> k_esft_layer_mix; k_esft_layer_mix.allocate(1, nd_profile, 1, nd_layer, 1, (nd_esft_max * nd_esft_max));
  [[maybe_unused]] Fal<double, 1> w_esft_mix; w_esft_mix.allocate(1, (nd_esft_max * nd_esft_max));
  [[maybe_unused]] Fal<double, 1> w_esft_mix_unsort; w_esft_mix_unsort.allocate(1, (nd_esft_max * nd_esft_max));
  [[maybe_unused]] Fal<double, 3> k_esft_layer_mix_red; k_esft_layer_mix_red.allocate(1, nd_profile, 1, nd_layer, 1, nd_esft_max);
  [[maybe_unused]] Fal<double, 1> w_esft_red; w_esft_red.allocate(1, (nd_esft_max + 1));
  [[maybe_unused]] Fal<double, 1> glim_mix_red; glim_mix_red.allocate(1, (nd_esft_max + 1));
  [[maybe_unused]] Fal<double, 1> w_esft_target; w_esft_target.allocate(1, nd_esft_max);
  [[maybe_unused]] Fal<double, 1> glim_target; glim_target.allocate(1, (nd_esft_max + 1));
  [[maybe_unused]] Fal<double, 1> w_esft_gauleg; w_esft_gauleg.allocate(1, nd_esft_max);
  [[maybe_unused]] Fal<double, 1> gpnt_gauleg; gpnt_gauleg.allocate(1, (nd_esft_max + 1));
  [[maybe_unused]] double xl = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> flux_direct_part; flux_direct_part.allocate(1, nd_flux_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 1> flux_direct_ground_part; flux_direct_ground_part.allocate(1, nd_flux_profile);
  [[maybe_unused]] Fal<double, 2> flux_total_part; flux_total_part.allocate(1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> actinic_flux_part; actinic_flux_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_direct_clear_part; flux_direct_clear_part.allocate(1, nd_flux_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_total_clear_part; flux_total_clear_part.allocate(1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> actinic_flux_clear_part; actinic_flux_clear_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> i_direct_part; i_direct_part.allocate(1, nd_radiance_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 3> radiance_part; radiance_part.allocate(1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  [[maybe_unused]] Fal<double, 2> photolysis_part; photolysis_part.allocate(1, nd_j_profile, 1, nd_viewing_level);
  [[maybe_unused]] double weight_incr = uninit_value<double>();
  [[maybe_unused]] double weight_blue_incr = uninit_value<double>();
  [[maybe_unused]] double weight_sub_band_incr = uninit_value<double>();
  [[maybe_unused]] int i_abs_major = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> contrib_funci_part; contrib_funci_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> contrib_funcf_part; contrib_funcf_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  n_esft_red = n_esft_red_in;
  if (((n_esft_red > 0) && (n_abs > 1))) {
    if (control.l_map_sub_bands) {
      ierr = 1;
      return;
    }
    calc_gauss_weight_90(ierr, n_esft_red, gpnt_gauleg.sec<1>(RG(1, n_esft_red, 1)).p, w_esft_gauleg.sec<1>(RG(1, n_esft_red, 1)).p);
    if (((gpnt_split < 1.0) && (gpnt_split > 0.0))) {
      xl = (0.5 * ((gpnt_split - 0.0)));
      {
        const auto _l9 = fview(w_esft_target.sec<1>(RG(1, n_esft_red, 1)));
        const auto _v8 = fview(w_esft_gauleg.sec<1>(RG(1, n_esft_red, 1)));
        for (int _i1 = 1; _i1 <= _l9.ext[0]; ++_i1)
          _l9.at(_i1) = (xl * _v8.at(_i1));
      }
      xl = (0.5 * ((1.0 - gpnt_split)));
      {
        const auto _l18 = fview(w_esft_target.sec<1>(RG((n_esft_red + 1), (2 * n_esft_red), 1)));
        const auto _v17 = fview(w_esft_gauleg.sec<1>(RG(1, n_esft_red, 1)));
        for (int _i10 = 1; _i10 <= _l18.ext[0]; ++_i10)
          _l18.at(_i10) = (xl * _v17.at(_i10));
      }
      n_esft_red = (2 * n_esft_red);
    } else {
      xl = 0.5;
      {
        const auto _l27 = fview(w_esft_target.sec<1>(RG(1, n_esft_red, 1)));
        const auto _v26 = fview(w_esft_gauleg.sec<1>(RG(1, n_esft_red, 1)));
        for (int _i19 = 1; _i19 <= _l27.ext[0]; ++_i19)
          _l27.at(_i19) = (xl * _v26.at(_i19));
      }
    }
  } else {
    k = 1;
    i_abs_band = index_abs(k);
    { const int _e28 = n_abs_esft(i_abs_band);
    for (iex = 1; iex <= _e28; ++iex) {
      w_esft_target(iex) = w_abs_esft(iex, i_abs_band);
    } }
    n_esft_red = n_abs_esft(i_abs_band);
  }
  glim_target(1) = 0.0;
  { const int _e29 = n_esft_red;
  for (iex = 1; iex <= _e29; ++iex) {
    glim_target((iex + 1)) = (glim_target(iex) + w_esft_target(iex));
  } }
  k = 1;
  i_abs_band = index_abs(k);
  {
    const auto _l38 = fview(k_esft_layer_mix_red.sec<3>(RG(1, n_profile, 1), RG(1, n_layer, 1), RG(1, n_abs_esft(i_abs_band), 1)));
    const auto _v37 = fview(k_abs_layer.sec<3>(RG(1, n_profile, 1), RG(1, n_layer, 1), RG(1, n_abs_esft(i_abs_band), 1), IX(i_abs_band)));
    for (int _i32 = 1; _i32 <= _l38.ext[2]; ++_i32)
      for (int _i31 = 1; _i31 <= _l38.ext[1]; ++_i31)
        for (int _i30 = 1; _i30 <= _l38.ext[0]; ++_i30)
          _l38.at(_i30, _i31, _i32) = _v37.at(_i30, _i31, _i32);
  }
  i_band_esft_mix_red = n_abs_esft(i_abs_band);
  {
    const auto _l47 = fview(w_esft_red.sec<1>(RG(1, i_band_esft_mix_red, 1)));
    const auto _v46 = fview(w_abs_esft.sec<1>(RG(1, i_band_esft_mix_red, 1), IX(i_abs_band)));
    for (int _i39 = 1; _i39 <= _l47.ext[0]; ++_i39)
      _l47.at(_i39) = _v46.at(_i39);
  }
  { const int _e48 = n_abs;
  for (k = 2; k <= _e48; ++k) {
    i_abs_band = index_abs(k);
    { const int _e49 = n_abs_esft(i_abs_band);
    for (iex = 1; iex <= _e49; ++iex) {
      { const int _e50 = i_band_esft_mix_red;
      for (iex_mix_red = 1; iex_mix_red <= _e50; ++iex_mix_red) {
        iex_mix = ((((iex_mix_red - 1)) * n_abs_esft(i_abs_band)) + iex);
        {
          const auto _l60 = fview(k_esft_layer_mix.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(iex_mix)));
          const auto _v58 = fview(k_esft_layer_mix_red.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(iex_mix_red)));
          const auto _v59 = fview(k_abs_layer.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(iex), IX(i_abs_band)));
          for (int _i52 = 1; _i52 <= _l60.ext[1]; ++_i52)
            for (int _i51 = 1; _i51 <= _l60.ext[0]; ++_i51)
              _l60.at(_i51, _i52) = (_v58.at(_i51, _i52) + _v59.at(_i51, _i52));
        }
        w_esft_mix_unsort(iex_mix) = (w_esft_red(iex_mix_red) * w_abs_esft(iex, i_abs_band));
      } }
    } }
    i_band_esft_mix = (i_band_esft_mix_red * n_abs_esft(i_abs_band));
    {
      const auto _l68 = fview(k_esft_layer_mix_red);
      for (int _i63 = 1; _i63 <= _l68.ext[2]; ++_i63)
        for (int _i62 = 1; _i62 <= _l68.ext[1]; ++_i62)
          for (int _i61 = 1; _i61 <= _l68.ext[0]; ++_i61)
            _l68.at(_i61, _i62, _i63) = 0.0;
    }
    { const int _e69 = n_profile;
    for (i_profile = 1; i_profile <= _e69; ++i_profile) {
      { const int _e70 = n_layer;
      for (i_layer = 1; i_layer <= _e70; ++i_layer) {
        {
          const auto _l79 = fview(w_esft_mix.sec<1>(RG(1, i_band_esft_mix, 1)));
          const auto _v78 = fview(w_esft_mix_unsort.sec<1>(RG(1, i_band_esft_mix, 1)));
          for (int _i71 = 1; _i71 <= _l79.ext[0]; ++_i71)
            _l79.at(_i71) = _v78.at(_i71);
        }
        quicksort(i_band_esft_mix, frt_pack(k_esft_layer_mix.sec<1>(IX(i_profile), IX(i_layer), RG(1, i_band_esft_mix, 1)), true).ptr(), w_esft_mix.sec<1>(RG(1, i_band_esft_mix, 1)).p);
        rebin_esft_terms(i_band_esft_mix, n_esft_red, i_profile, i_layer, w_esft_target.p, glim_target.p, k_esft_layer_mix.p, w_esft_mix.p, k_esft_layer_mix_red.p, glim_mix_red.p, nd_profile, nd_layer, nd_esft_max);
      } }
    } }
    i_band_esft_mix_red = n_esft_red;
    {
      const auto _l88 = fview(w_esft_red.sec<1>(RG(1, n_esft_red, 1)));
      const auto _v87 = fview(w_esft_target.sec<1>(RG(1, n_esft_red, 1)));
      for (int _i80 = 1; _i80 <= _l88.ext[0]; ++_i80)
        _l88.at(_i80) = _v87.at(_i80);
    }
  } }
  { const int _e89 = n_esft_red;
  for (iex = 1; iex <= _e89; ++iex) {
    if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
      if ((isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          { const int _e90 = n_profile;
          for (l = 1; l <= _e90; ++l) {
            d_planck_flux_surface(l) = 0.0e+00;
            flux_inc_down(l) = 0.0e+00;
            flux_inc_direct(l) = 0.0e+00;
          } }
        } else {
          { const int _e91 = n_profile;
          for (l = 1; l <= _e91; ++l) {
            d_planck_flux_surface(l) = 0.0e+00;
            flux_inc_down(l) = (solar_irrad(l) / zen_0(l));
            flux_inc_direct(l) = (solar_irrad(l) / zen_0(l));
          } }
        }
      } else if ((isolir == ip_infra_red)) {
        { const int _e92 = n_profile;
        for (l = 1; l <= _e92; ++l) {
          flux_inc_direct(l) = 0.0e+00;
          flux_direct_part(l, n_layer) = 0.0e+00;
          flux_inc_down(l) = (-planck.flux(l, 0));
          d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
        } }
        if (l_clear) {
          { const int _e93 = n_profile;
          for (l = 1; l <= _e93; ++l) {
            flux_direct_clear_part(l, n_layer) = 0.0e+00;
          } }
        }
      }
    } else if ((i_angular_integration == ip_spherical_harmonic)) {
      if ((isolir == ip_solar)) {
        { const int _e94 = n_profile;
        for (l = 1; l <= _e94; ++l) {
          i_direct_part(l, 0) = solar_irrad(l);
          flux_inc_down(l) = 0.0e+00;
        } }
      } else {
        { const int _e95 = n_profile;
        for (l = 1; l <= _e95; ++l) {
          flux_inc_down(l) = (-planck.flux(l, 0));
          d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
        } }
      }
    }
    {
      const auto _l104 = fview(k_gas_abs.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1)));
      const auto _v103 = fview(k_esft_layer_mix_red.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(iex)));
      for (int _i97 = 1; _i97 <= _l104.ext[1]; ++_i97)
        for (int _i96 = 1; _i96 <= _l104.ext[0]; ++_i96)
          _l104.at(_i96, _i97) = _v103.at(_i96, _i97);
    }
    monochromatic_radiance(ierr, control, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, n_k_term_inner_dummy, k_gas_abs.p, false, dummy_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, i_direct_part.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, iex, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_part.p, flux_total_part.p, l_actinic, actinic_flux_part.p, radiance_part.p, photolysis_part.p, l_clear, i_solver_clear, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff, nd_k_term_inner_dummy);
    weight_incr = (control.weight_band(i_band) * w_esft_target(iex));
    i_abs_major = index_abs(1);
    weight_sub_band_incr = (weight_incr / w_abs_esft(iex, i_abs_major));
    {
      const auto _l112 = fview(iex_minor);
      for (int _i105 = 1; _i105 <= _l112.ext[0]; ++_i105)
        _l112.at(_i105) = 0;
    }
    if (control.l_blue_flux_surf) weight_blue_incr = (spectrum.solar.weight_blue(i_band) * w_esft_target(iex));
    augment_radiance(control, spectrum, atm, bound, radout, i_band, iex, iex_minor.p, n_profile, n_layer, n_viewing_level, n_direction, l_clear, l_initial, l_initial_band.p, l_initial_channel.p, weight_incr, weight_blue_incr, weight_sub_band_incr, i_direct.p, flux_direct_part.p, flux_total_part.p, actinic_flux_part.p, i_direct_part.p, radiance_part.p, photolysis_part.p, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, k_abs_layer.p, photol.p, sph, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, dimen.nd_channel, nd_abs, nd_esft_term);
    if (l_tile) {
      if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
        if (control.l_spherical_solar) {
          { const int _e113 = n_profile;
          for (l = 1; l <= _e113; ++l) {
            flux_direct_ground_part(l) = sph.allsky.flux_direct(l, (n_layer + 1));
          } }
        } else {
          { const int _e114 = n_profile;
          for (l = 1; l <= _e114; ++l) {
            flux_direct_ground_part(l) = flux_direct_part(l, n_layer);
          } }
        }
      }
      augment_tiled_radiance(control, spectrum, radout, i_band, iex, iex_minor.p, n_point_tile, n_tile, list_tile.p, l_initial_channel_tile.p, weight_incr, weight_blue_incr, weight_sub_band_incr, rho_alb_tile.p, flux_direct_ground_part.p, &flux_total_part(1, ((2 * n_layer) + 2)), planck.flux_tile.p, planck.flux.sec<1>(RG(planck.flux.lbound(1), planck.flux.ubound(1), 1), IX(n_layer)).p, nd_flux_profile, nd_point_tile, nd_tile, nd_brdf_basis_fnc, dimen.nd_channel, nd_abs);
    }
  } }
}

}  // namespace lfric::physics
