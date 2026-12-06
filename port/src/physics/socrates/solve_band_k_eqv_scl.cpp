// solve_band_k_eqv_scl (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solve_band_k_eqv_scl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/diffusivity_factor.hpp"
#include "physics/socrates/vectlib_mod.hpp"
#include "physics/socrates/monochromatic_gas_flux.hpp"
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

// solve_band_k_eqv_scl (solve_band_k_eqv_scl.f90 lines 30-1353)
void solve_band_k_eqv_scl(int& ierr, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, strbound& bound, strout& radout, int n_profile, int n_layer, double* d_mass_p, int i_angular_integration, int i_2stream, int n_order_phase, lg l_rescale, int n_order_gauss, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, int i_scatter_method_band, int* i_scatter_method_term_p, int i_solver, int i_band, int n_abs, int* index_abs_p, int* n_abs_esft_p, double* k_abs_layer_p, double* w_abs_esft_p, int isolir, double* zen_0_p, double* solar_irrad_p, strsphgeo& sph, strplanck& planck, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, double* diff_albedo_basis_p, lg l_tile, int n_point_tile, int n_tile, int* list_tile_p, double* rho_alb_tile_p, str_ss_prop& ss_prop, strqy* photol_p, lg* l_photol_only_p, lg l_cloud, int i_cloud, int n_cloud_top, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, lg* l_cloud_cmp_p, int* n_cloud_profile_p, int* i_cloud_profile_p, int* i_cloud_type_p, int nd_cloud_component, int i_cloud_representation, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* i_direct_p, lg& l_initial, lg* l_initial_band_p, lg* l_initial_channel_p, lg* l_initial_channel_tile_p, lg l_actinic, lg l_clear, int i_solver_clear, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_abs, int nd_esft_term, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction, int nd_source_coeff, int nd_point_tile, int nd_tile) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_surf_alb_diff;
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::ip_scatter_hybrid;
  using rad_pcf::ip_scatter_full;
  using diffusivity_factor::diffusivity_factor_minor;
  Fa<double, 2> d_mass(d_mass_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_radiance_profile, 1, nd_sph_coeff);
  Fa<int, 2> i_scatter_method_term(i_scatter_method_term_p, 1, nd_esft_term, 1, nd_abs);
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
  Fa<double, 1> diff_albedo_basis(diff_albedo_basis_p, 1, nd_brdf_basis_fnc);
  Fa<int, 1> list_tile(list_tile_p, 1, nd_point_tile);
  Fa<double, 3> rho_alb_tile(rho_alb_tile_p, 1, nd_point_tile, 1, nd_brdf_basis_fnc, 1, nd_tile);
  Fa<strqy, 1> photol(photol_p, 1, spectrum.photol.n_pathway);
  Fa<lg, 1> l_photol_only(l_photol_only_p, 1, nd_abs);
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
  Fa<lg, 1> l_initial_band(l_initial_band_p, 1, spectrum.dim.nd_band);
  Fa<lg, 1> l_initial_channel(l_initial_channel_p, 1, dimen.nd_channel);
  Fa<lg, 1> l_initial_channel_tile(l_initial_channel_tile_p, 1, dimen.nd_channel);
  constexpr int n_k_term_inner_dummy = 1;
  constexpr int nd_k_term_inner_dummy = 1;
  constexpr double trans_strong = 0.999;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLVE_BAND_K_EQV_SCL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i_abs = uninit_value<int>();
  [[maybe_unused]] int i_abs_band = uninit_value<int>();
  [[maybe_unused]] int iex = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> iex_minor; iex_minor.allocate(1, nd_abs);
  [[maybe_unused]] int i_scatter_method = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> d_planck_flux_surface; d_planck_flux_surface.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_direct; flux_inc_direct.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_down; flux_inc_down.allocate(1, nd_profile);
  [[maybe_unused]] double esft_weight = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> adjust_solar_ke; adjust_solar_ke.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> k_eqv; k_eqv.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> k_grey; k_grey.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> tau_gas; tau_gas.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> k_gas_abs; k_gas_abs.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> diffuse_albedo; diffuse_albedo.allocate(1, nd_profile);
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
  [[maybe_unused]] Fal<double, 3> sum_flux; sum_flux.allocate(1, nd_profile, 1, ((2 * nd_layer) + 2), 1, nd_abs);
  [[maybe_unused]] Fal<double, 3> sum_k_flux; sum_k_flux.allocate(1, nd_profile, 1, ((2 * nd_layer) + 2), 1, nd_abs);
  [[maybe_unused]] Fal<double, 2> flux_term; flux_term.allocate(1, nd_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> flux_direct_term; flux_direct_term.allocate(1, nd_profile, 0, (nd_layer + 1));
  [[maybe_unused]] Fal<double, 2> flux_gas; flux_gas.allocate(1, nd_profile, 0, (nd_layer + 1));
  [[maybe_unused]] Fal<double, 2> sph_flux_gas; sph_flux_gas.allocate(1, nd_profile, 0, (nd_layer + 1));
  [[maybe_unused]] double layer_inc_flux = uninit_value<double>();
  [[maybe_unused]] double layer_inc_k_flux = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> k_min; k_min.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double sum_weight = uninit_value<double>();
  [[maybe_unused]] Fal<double, 3> sph_mass_path;
  [[maybe_unused]] Fal<double, 2> contrib_funci_part; contrib_funci_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> contrib_funcf_part; contrib_funcf_part.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 1> temp; temp.allocate(1, n_profile);
  [[maybe_unused]] Fal<double, 1> temp_exp; temp_exp.allocate(1, n_profile);
  static double temp_max = std::log((1.0 / std::numeric_limits<double>::epsilon()));
  static double temp_max_sph = (std::log(std::numeric_limits<double>::max()) / 2.0);
  static double eps = std::numeric_limits<double>::epsilon();
  [[maybe_unused]] int path_base = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> lowest_lit; lowest_lit.allocate(1, nd_profile);
  [[maybe_unused]] int n_strong = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> strong_list; strong_list.allocate(1, nd_profile);
  [[maybe_unused]] Fal<lg, 1> strong_mask; strong_mask.allocate(1, nd_profile);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  i_abs = index_abs(1);
  if ((isolir == ip_solar)) {
    { const int _e1 = n_layer;
    for (i = 1; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        adjust_solar_ke(l, i) = 1.0e+00;
        k_eqv(l, i) = 0.0e+00;
        k_grey(l, i) = 0.0e+00;
      } }
    } }
    if (control.l_spherical_solar) {
      { const int _e3 = (n_layer + 1);
      for (i = 0; i <= _e3; ++i) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          sph.common.adjust_solar_ke(l, i) = 1.0e+00;
        } }
      } }
      sph_mass_path.allocate(1, n_profile, 1, n_layer, 0, (n_layer + 1));
      { const int _e5 = (n_layer + 1);
      for (ii = 0; ii <= _e5; ++ii) {
        { const int _e6 = n_layer;
        for (i = 1; i <= _e6; ++i) {
          { const int _e7 = n_profile;
          for (l = 1; l <= _e7; ++l) {
            sph_mass_path(l, i, ii) = (d_mass(l, i) * sph.common.path(l, i, ii));
          } }
        } }
      } }
    }
    { const int _e8 = n_abs;
    for (j = 2; j <= _e8; ++j) {
      i_abs_band = index_abs(j);
      if (l_photol_only(i_abs_band)) continue;
      if (((n_abs_esft(i_abs_band) == 1) && control.l_spherical_solar)) {
        { const int _e9 = n_layer;
        for (i = 1; i <= _e9; ++i) {
          { const int _e10 = n_profile;
          for (l = 1; l <= _e10; ++l) {
            k_grey(l, i) = (k_grey(l, i) + k_abs_layer(l, i, 1, i_abs_band));
          } }
        } }
        continue;
      }
      if (control.l_spherical_solar) {
        { const int _e11 = (n_layer + 1);
        for (ii = 0; ii <= _e11; ++ii) {
          { const int _e12 = n_profile;
          for (l = 1; l <= _e12; ++l) {
            sph_flux_gas(l, ii) = 0.0e+00;
            if ((bound.lit(l, ii) > 0.0)) lowest_lit(l) = ii;
          } }
        } }
        { const int _e13 = n_profile;
        for (l = 1; l <= _e13; ++l) {
          sum_flux(l, n_layer, j) = 0.0e+00;
        } }
        { const int _e14 = n_layer;
        for (i = 1; i <= _e14; ++i) {
          { const int _e15 = n_profile;
          for (l = 1; l <= _e15; ++l) {
            flux_gas(l, i) = 0.0e+00;
            sum_k_flux(l, i, j) = 0.0e+00;
          } }
        } }
      } else {
        { const int _e16 = n_profile;
        for (l = 1; l <= _e16; ++l) {
          flux_gas(l, 0) = 1.0e+00;
          sum_flux(l, n_layer, j) = 0.0e+00;
        } }
        { const int _e17 = n_layer;
        for (i = 1; i <= _e17; ++i) {
          { const int _e18 = n_profile;
          for (l = 1; l <= _e18; ++l) {
            flux_gas(l, i) = 0.0e+00;
            sum_k_flux(l, i, j) = 0.0e+00;
          } }
        } }
      }
      {
        const auto _l27 = fview(k_min);
        const auto _v26 = fview(k_min);
        for (int _i20 = 1; _i20 <= _l27.ext[1]; ++_i20)
          for (int _i19 = 1; _i19 <= _l27.ext[0]; ++_i19)
            _l27.at(_i19, _i20) = std::numeric_limits<double>::max();
      }
      sum_weight = 0.0;
      { const int _e28 = n_abs_esft(i_abs_band);
      for (iex = 1; iex <= _e28; ++iex) {
        esft_weight = w_abs_esft(iex, i_abs_band);
        sum_weight = (sum_weight + esft_weight);
        if (control.l_spherical_solar) {
          { const int _e29 = n_profile;
          for (l = 1; l <= _e29; ++l) {
            ii = lowest_lit(l);
            path_base = sph.common.path_base(l, ii);
            temp(l) = [&]() { const auto _v37 = fview(k_abs_layer.sec<1>(IX(l), RG(1, path_base, 1), IX(iex), IX(i_abs_band))); const auto _v38 = fview(sph_mass_path.sec<1>(IX(l), RG(1, path_base, 1), IX(ii))); double _acc = double(0); for (int _i30 = 1; _i30 <= _v37.ext[0]; ++_i30) { _acc = _acc + ((-(_v37.at(_i30) * _v38.at(_i30)))); } return _acc; }();
          } }
          exp_v(n_profile, temp.p, temp_exp.p);
          { const int _e39 = n_profile;
          for (l = 1; l <= _e39; ++l) {
            ii = lowest_lit(l);
            flux_direct_term(l, ii) = (esft_weight * temp_exp(l));
          } }
        } else if ((i_angular_integration == ip_two_stream)) {
          { const int _e40 = n_profile;
          for (l = 1; l <= _e40; ++l) {
            flux_direct_term(l, 0) = esft_weight;
          } }
          { const int _e41 = n_layer;
          for (i = 1; i <= _e41; ++i) {
            { const int _e42 = n_profile;
            for (l = 1; l <= _e42; ++l) {
              temp(l) = (-((k_abs_layer(l, i, iex, i_abs_band) * d_mass(l, i)) * zen_0(l)));
            } }
            exp_v(n_profile, temp.p, temp_exp.p);
            { const int _e43 = n_profile;
            for (l = 1; l <= _e43; ++l) {
              flux_direct_term(l, i) = (flux_direct_term(l, (i - 1)) * temp_exp(l));
              flux_gas(l, i) = (flux_gas(l, i) + flux_direct_term(l, i));
            } }
          } }
        } else if ((i_angular_integration == ip_spherical_harmonic)) {
          { const int _e44 = n_profile;
          for (l = 1; l <= _e44; ++l) {
            flux_direct_term(l, 0) = esft_weight;
          } }
          { const int _e45 = n_layer;
          for (i = 1; i <= _e45; ++i) {
            { const int _e46 = n_profile;
            for (l = 1; l <= _e46; ++l) {
              flux_direct_term(l, i) = (flux_direct_term(l, (i - 1)) * std::exp((-((k_abs_layer(l, i, iex, i_abs_band) * d_mass(l, i)) / zen_0(l)))));
              flux_gas(l, i) = (flux_gas(l, i) + flux_direct_term(l, i));
            } }
          } }
        }
        if (control.l_spherical_solar) {
          { const int _e47 = n_layer;
          for (i = 1; i <= _e47; ++i) {
            { const int _e48 = n_profile;
            for (l = 1; l <= _e48; ++l) {
              ii = lowest_lit(l);
              sum_k_flux(l, i, j) = (sum_k_flux(l, i, j) + (k_abs_layer(l, i, iex, i_abs_band) * flux_direct_term(l, ii)));
              k_min(l, i) = fmin2(k_min(l, i), k_abs_layer(l, i, iex, i_abs_band));
            } }
          } }
          { const int _e49 = n_profile;
          for (l = 1; l <= _e49; ++l) {
            ii = lowest_lit(l);
            sum_flux(l, n_layer, j) = (sum_flux(l, n_layer, j) + flux_direct_term(l, ii));
          } }
        } else {
          { const int _e50 = n_layer;
          for (i = 1; i <= _e50; ++i) {
            { const int _e51 = n_profile;
            for (l = 1; l <= _e51; ++l) {
              sum_k_flux(l, i, j) = (sum_k_flux(l, i, j) + (k_abs_layer(l, i, iex, i_abs_band) * flux_direct_term(l, n_layer)));
              k_min(l, i) = fmin2(k_min(l, i), k_abs_layer(l, i, iex, i_abs_band));
            } }
          } }
          { const int _e52 = n_profile;
          for (l = 1; l <= _e52; ++l) {
            sum_flux(l, n_layer, j) = (sum_flux(l, n_layer, j) + flux_direct_term(l, n_layer));
          } }
        }
      } }
      if (control.l_spherical_solar) {
        n_strong = 0;
        { const int _e53 = n_profile;
        for (l = 1; l <= _e53; ++l) {
          if ((sum_flux(l, n_layer, j) < trans_strong)) {
            n_strong = (n_strong + 1);
            strong_list(n_strong) = l;
            strong_mask(l) = true;
          } else {
            strong_mask(l) = false;
          }
        } }
        { const int _e54 = n_layer;
        for (i = 1; i <= _e54; ++i) {
          { const int _e55 = n_profile;
          for (l = 1; l <= _e55; ++l) {
            if (strong_mask(l)) {
              if ((sum_flux(l, n_layer, j) > eps)) {
                k_eqv(l, i) = (k_eqv(l, i) + (sum_k_flux(l, i, j) / sum_flux(l, n_layer, j)));
              } else {
                k_eqv(l, i) = (k_eqv(l, i) + k_min(l, i));
              }
            } else {
              k_grey(l, i) = (k_grey(l, i) + (sum_k_flux(l, i, j) / sum_flux(l, n_layer, j)));
            }
          } }
        } }
        if ((n_strong > 0)) {
          { const int _e56 = n_abs_esft(i_abs_band);
          for (iex = 1; iex <= _e56; ++iex) {
            esft_weight = w_abs_esft(iex, i_abs_band);
            { const int _e57 = (n_layer + 1);
            for (ii = 0; ii <= _e57; ++ii) {
              { const int _e58 = n_strong;
              for (ll = 1; ll <= _e58; ++ll) {
                l = strong_list(ll);
                path_base = sph.common.path_base(l, ii);
                temp(ll) = [&]() { const auto _v66 = fview(k_abs_layer.sec<1>(IX(l), RG(1, path_base, 1), IX(iex), IX(i_abs_band))); const auto _v67 = fview(sph_mass_path.sec<1>(IX(l), RG(1, path_base, 1), IX(ii))); double _acc = double(0); for (int _i59 = 1; _i59 <= _v66.ext[0]; ++_i59) { _acc = _acc + ((-(_v66.at(_i59) * _v67.at(_i59)))); } return _acc; }();
              } }
              exp_v(n_strong, temp.p, temp_exp.p);
              { const int _e68 = n_strong;
              for (ll = 1; ll <= _e68; ++ll) {
                l = strong_list(ll);
                flux_direct_term(l, ii) = (esft_weight * temp_exp(ll));
                sph_flux_gas(l, ii) = (sph_flux_gas(l, ii) + flux_direct_term(l, ii));
              } }
            } }
            { const int _e69 = n_layer;
            for (i = 1; i <= _e69; ++i) {
              { const int _e70 = n_strong;
              for (ll = 1; ll <= _e70; ++ll) {
                l = strong_list(ll);
                temp(ll) = (-((k_abs_layer(l, i, iex, i_abs_band) * d_mass(l, i)) * sph.common.path_div(l, i)));
              } }
              exp_v(n_strong, temp.p, temp_exp.p);
              { const int _e71 = n_strong;
              for (ll = 1; ll <= _e71; ++ll) {
                l = strong_list(ll);
                flux_gas(l, i) = (flux_gas(l, i) + (flux_direct_term(l, i) * temp_exp(ll)));
              } }
            } }
          } }
          { const int _e72 = n_layer;
          for (i = 1; i <= _e72; ++i) {
            { const int _e73 = n_strong;
            for (ll = 1; ll <= _e73; ++ll) {
              l = strong_list(ll);
              if ((sph_flux_gas(l, i) > 0.0e+00)) {
                adjust_solar_ke(l, i) = ((adjust_solar_ke(l, i) * flux_gas(l, i)) / sph_flux_gas(l, i));
              }
            } }
          } }
          { const int _e74 = (n_layer + 1);
          for (ii = 0; ii <= _e74; ++ii) {
            { const int _e75 = n_strong;
            for (ll = 1; ll <= _e75; ++ll) {
              l = strong_list(ll);
              sph.common.adjust_solar_ke(l, ii) = ((sph.common.adjust_solar_ke(l, ii) * sph_flux_gas(l, ii)) / sum_weight);
            } }
          } }
        }
      } else {
        { const int _e76 = n_layer;
        for (i = 1; i <= _e76; ++i) {
          { const int _e77 = n_profile;
          for (l = 1; l <= _e77; ++l) {
            if ((sum_flux(l, n_layer, j) > 0.0e+00)) {
              k_eqv(l, i) = (k_eqv(l, i) + (sum_k_flux(l, i, j) / sum_flux(l, n_layer, j)));
            } else {
              k_eqv(l, i) = (k_eqv(l, i) + k_min(l, i));
            }
            if ((flux_gas(l, (i - 1)) > 0.0e+00)) {
              adjust_solar_ke(l, i) = ((adjust_solar_ke(l, i) * flux_gas(l, i)) / flux_gas(l, (i - 1)));
            }
          } }
        } }
      }
    } }
    if (control.l_spherical_solar) {
      { const int _e78 = (n_layer + 1);
      for (ii = 0; ii <= _e78; ++ii) {
        { const int _e79 = n_profile;
        for (l = 1; l <= _e79; ++l) {
          path_base = sph.common.path_base(l, ii);
          temp(l) = [&]() { const auto _v87 = fview(k_eqv.sec<1>(IX(l), RG(1, path_base, 1))); const auto _v88 = fview(sph_mass_path.sec<1>(IX(l), RG(1, path_base, 1), IX(ii))); double _acc = double(0); for (int _i80 = 1; _i80 <= _v87.ext[0]; ++_i80) { _acc = _acc + ((_v87.at(_i80) * _v88.at(_i80))); } return _acc; }();
          temp(l) = fmin2(temp(l), temp_max_sph);
        } }
        exp_v(n_profile, temp.p, temp_exp.p);
        { const int _e89 = n_profile;
        for (l = 1; l <= _e89; ++l) {
          sph.common.adjust_solar_ke(l, ii) = (sph.common.adjust_solar_ke(l, ii) * temp_exp(l));
        } }
      } }
      sph_mass_path.deallocate();
      { const int _e90 = n_layer;
      for (i = 1; i <= _e90; ++i) {
        { const int _e91 = n_profile;
        for (l = 1; l <= _e91; ++l) {
          temp(l) = fmin2(((k_eqv(l, i) * d_mass(l, i)) * sph.common.path_div(l, i)), temp_max_sph);
        } }
        exp_v(n_profile, temp.p, temp_exp.p);
        { const int _e92 = n_profile;
        for (l = 1; l <= _e92; ++l) {
          adjust_solar_ke(l, i) = (adjust_solar_ke(l, i) * temp_exp(l));
        } }
      } }
    } else if ((i_angular_integration == ip_two_stream)) {
      { const int _e93 = n_layer;
      for (i = 1; i <= _e93; ++i) {
        { const int _e94 = n_profile;
        for (l = 1; l <= _e94; ++l) {
          temp(l) = fmin2(((k_eqv(l, i) * d_mass(l, i)) * zen_0(l)), temp_max);
        } }
        exp_v(n_profile, temp.p, temp_exp.p);
        { const int _e95 = n_profile;
        for (l = 1; l <= _e95; ++l) {
          adjust_solar_ke(l, i) = (adjust_solar_ke(l, i) * temp_exp(l));
        } }
      } }
    } else if ((i_angular_integration == ip_spherical_harmonic)) {
      { const int _e96 = n_layer;
      for (i = 1; i <= _e96; ++i) {
        { const int _e97 = n_profile;
        for (l = 1; l <= _e97; ++l) {
          temp(l) = ((k_eqv(l, i) * d_mass(l, i)) / zen_0(l));
        } }
        exp_v(n_profile, temp.p, temp_exp.p);
        { const int _e98 = n_profile;
        for (l = 1; l <= _e98; ++l) {
          adjust_solar_ke(l, i) = (adjust_solar_ke(l, i) * temp_exp(l));
        } }
      } }
    }
  } else if ((isolir == ip_infra_red)) {
    if ((i_angular_integration == ip_two_stream)) {
      { const int _e99 = n_profile;
      for (l = 1; l <= _e99; ++l) {
        diffuse_albedo(l) = rho_alb(l, ip_surf_alb_diff);
      } }
    } else if ((i_angular_integration == ip_ir_gauss)) {
      { const int _e100 = n_profile;
      for (l = 1; l <= _e100; ++l) {
        diffuse_albedo(l) = 0.0e+00;
      } }
    } else if ((i_angular_integration == ip_spherical_harmonic)) {
      { const int _e101 = n_profile;
      for (l = 1; l <= _e101; ++l) {
        diffuse_albedo(l) = (rho_alb(l, 1) * diff_albedo_basis(1));
      } }
      { const int _e102 = n_brdf_basis_fnc;
      for (j = 1; j <= _e102; ++j) {
        { const int _e103 = n_profile;
        for (l = 1; l <= _e103; ++l) {
          diffuse_albedo(l) = (rho_alb(l, j) * diff_albedo_basis(j));
        } }
      } }
    }
    { const int _e104 = n_layer;
    for (i = 1; i <= _e104; ++i) {
      { const int _e105 = n_profile;
      for (l = 1; l <= _e105; ++l) {
        k_eqv(l, i) = 0.0e+00;
        k_grey(l, i) = 0.0e+00;
      } }
    } }
    { const int _e106 = n_abs;
    for (j = 2; j <= _e106; ++j) {
      i_abs_band = index_abs(j);
      if (l_photol_only(i_abs_band)) continue;
      if (((n_abs_esft(i_abs_band) == 1) && control.l_grey_single)) {
        { const int _e107 = n_layer;
        for (i = 1; i <= _e107; ++i) {
          { const int _e108 = n_profile;
          for (l = 1; l <= _e108; ++l) {
            k_grey(l, i) = (k_grey(l, i) + k_abs_layer(l, i, 1, i_abs_band));
          } }
        } }
        continue;
      }
      { const int _e109 = ((2 * n_layer) + 2);
      for (i = 1; i <= _e109; ++i) {
        { const int _e110 = n_profile;
        for (l = 1; l <= _e110; ++l) {
          sum_flux(l, i, j) = 0.0e+00;
          sum_k_flux(l, i, j) = 0.0e+00;
        } }
      } }
      {
        const auto _l119 = fview(k_min);
        const auto _v118 = fview(k_min);
        for (int _i112 = 1; _i112 <= _l119.ext[1]; ++_i112)
          for (int _i111 = 1; _i111 <= _l119.ext[0]; ++_i111)
            _l119.at(_i111, _i112) = std::numeric_limits<double>::max();
      }
      { const int _e120 = n_abs_esft(i_abs_band);
      for (iex = 1; iex <= _e120; ++iex) {
        esft_weight = w_abs_esft(iex, i_abs_band);
        { const int _e121 = n_profile;
        for (l = 1; l <= _e121; ++l) {
          flux_inc_direct(l) = 0.0e+00;
          flux_inc_down(l) = (-planck.flux(l, 0));
          d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
        } }
        { const int _e122 = n_layer;
        for (i = 1; i <= _e122; ++i) {
          { const int _e123 = n_profile;
          for (l = 1; l <= _e123; ++l) {
            tau_gas(l, i) = (k_abs_layer(l, i, iex, i_abs_band) * d_mass(l, i));
            k_min(l, i) = fmin2(k_min(l, i), k_abs_layer(l, i, iex, i_abs_band));
          } }
        } }
        monochromatic_gas_flux(n_profile, n_layer, tau_gas.p, isolir, zen_0.p, flux_inc_direct.p, flux_inc_down.p, planck.diff.p, d_planck_flux_surface.p, diffuse_albedo.p, diffuse_albedo.p, diffusivity_factor_minor, flux_direct_term.p, flux_term.p, nd_profile, nd_layer);
        { const int _e124 = ((2 * n_layer) + 1);
        for (i = 2; i <= _e124; ++i) {
          { const int _e125 = n_profile;
          for (l = 1; l <= _e125; ++l) {
            sum_k_flux(l, i, j) = (sum_k_flux(l, i, j) + ((k_abs_layer(l, (i / 2), iex, i_abs_band) * esft_weight) * std::abs(flux_term(l, i))));
            sum_flux(l, i, j) = (sum_flux(l, i, j) + (esft_weight * std::abs(flux_term(l, i))));
          } }
        } }
      } }
      { const int _e126 = n_layer;
      for (i = 1; i <= _e126; ++i) {
        { const int _e127 = n_profile;
        for (l = 1; l <= _e127; ++l) {
          layer_inc_k_flux = (sum_k_flux(l, (2 * i), j) + sum_k_flux(l, ((2 * i) + 1), j));
          layer_inc_flux = (sum_flux(l, (2 * i), j) + sum_flux(l, ((2 * i) + 1), j));
          if ((layer_inc_flux > 0.0)) {
            k_eqv(l, i) = (k_eqv(l, i) + (layer_inc_k_flux / layer_inc_flux));
          } else {
            k_eqv(l, i) = (k_eqv(l, i) + k_min(l, i));
          }
        } }
      } }
    } }
  }
  { const int _e128 = (n_cloud_top - 1);
  for (i = 1; i <= _e128; ++i) {
    { const int _e129 = n_profile;
    for (l = 1; l <= _e129; ++l) {
      ss_prop.k_grey_tot_clr(l, i) = ((ss_prop.k_grey_tot_clr(l, i) + k_eqv(l, i)) + k_grey(l, i));
    } }
  } }
  { const int _e130 = n_layer;
  for (i = n_cloud_top; i <= _e130; ++i) {
    { const int _e131 = n_profile;
    for (l = 1; l <= _e131; ++l) {
      ss_prop.k_grey_tot(l, i, 0) = ((ss_prop.k_grey_tot(l, i, 0) + k_eqv(l, i)) + k_grey(l, i));
    } }
  } }
  if (l_cloud) {
    { const int _e132 = cld.n_cloud_type;
    for (k = 1; k <= _e132; ++k) {
      { const int _e133 = n_layer;
      for (i = n_cloud_top; i <= _e133; ++i) {
        { const int _e134 = n_profile;
        for (l = 1; l <= _e134; ++l) {
          ss_prop.k_grey_tot(l, i, k) = ((ss_prop.k_grey_tot(l, i, k) + k_eqv(l, i)) + k_grey(l, i));
        } }
      } }
    } }
  }
  { const int _e135 = n_abs_esft(i_abs);
  for (iex = 1; iex <= _e135; ++iex) {
    if ((i_scatter_method_band == ip_scatter_hybrid)) {
      i_scatter_method = i_scatter_method_term(iex, i_abs);
    } else {
      i_scatter_method = i_scatter_method_band;
    }
    if ((i_scatter_method <= 0)) i_scatter_method = ip_scatter_full;
    esft_weight = w_abs_esft(iex, i_abs);
    if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
      if ((isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          { const int _e136 = n_profile;
          for (l = 1; l <= _e136; ++l) {
            d_planck_flux_surface(l) = 0.0e+00;
            flux_inc_down(l) = 0.0e+00;
            flux_inc_direct(l) = 0.0e+00;
          } }
        } else {
          { const int _e137 = n_profile;
          for (l = 1; l <= _e137; ++l) {
            d_planck_flux_surface(l) = 0.0e+00;
            flux_inc_down(l) = (solar_irrad(l) / zen_0(l));
            flux_inc_direct(l) = (solar_irrad(l) / zen_0(l));
          } }
        }
      } else if ((isolir == ip_infra_red)) {
        { const int _e138 = n_profile;
        for (l = 1; l <= _e138; ++l) {
          flux_inc_direct(l) = 0.0e+00;
          flux_direct_part(l, n_layer) = 0.0e+00;
          flux_inc_down(l) = (-planck.flux(l, 0));
          d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
        } }
        if (l_clear) {
          { const int _e139 = n_profile;
          for (l = 1; l <= _e139; ++l) {
            flux_direct_clear_part(l, n_layer) = 0.0e+00;
          } }
        }
      }
    } else if ((i_angular_integration == ip_spherical_harmonic)) {
      if ((isolir == ip_solar)) {
        { const int _e140 = n_profile;
        for (l = 1; l <= _e140; ++l) {
          i_direct_part(l, 0) = solar_irrad(l);
          flux_inc_down(l) = 0.0e+00;
        } }
      } else {
        { const int _e141 = n_profile;
        for (l = 1; l <= _e141; ++l) {
          flux_inc_down(l) = (-planck.flux(l, 0));
          d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
        } }
      }
    }
    if (l_photol_only(i_abs)) {
      { const int _e142 = n_layer;
      for (i = 1; i <= _e142; ++i) {
        { const int _e143 = n_profile;
        for (l = 1; l <= _e143; ++l) {
          k_gas_abs(l, i) = 0.0;
        } }
      } }
    } else {
      { const int _e144 = n_layer;
      for (i = 1; i <= _e144; ++i) {
        { const int _e145 = n_profile;
        for (l = 1; l <= _e145; ++l) {
          k_gas_abs(l, i) = k_abs_layer(l, i, iex, i_abs);
        } }
      } }
    }
    if ((i_cloud == ip_cloud_mcica)) {
      mcica_sample(ierr, control, dimen, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, k_gas_abs.p, true, adjust_solar_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, l_cloud_cmp.p, n_cloud_profile.p, i_cloud_profile.p, i_cloud_type.p, nd_cloud_component, iex, i_band, i_cloud_representation, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_part.p, flux_total_part.p, l_actinic, actinic_flux_part.p, i_solver_clear, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff);
    } else {
      monochromatic_radiance(ierr, control, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, n_k_term_inner_dummy, k_gas_abs.p, true, adjust_solar_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, i_direct_part.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, iex, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_part.p, flux_total_part.p, l_actinic, actinic_flux_part.p, radiance_part.p, photolysis_part.p, l_clear, i_solver_clear, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff, nd_k_term_inner_dummy);
    }
    weight_incr = (control.weight_band(i_band) * esft_weight);
    weight_sub_band_incr = control.weight_band(i_band);
    {
      const auto _l153 = fview(iex_minor);
      for (int _i146 = 1; _i146 <= _l153.ext[0]; ++_i146)
        _l153.at(_i146) = 0;
    }
    if (control.l_blue_flux_surf) weight_blue_incr = (spectrum.solar.weight_blue(i_band) * esft_weight);
    augment_radiance(control, spectrum, atm, bound, radout, i_band, iex, iex_minor.p, n_profile, n_layer, n_viewing_level, n_direction, l_clear, l_initial, l_initial_band.p, l_initial_channel.p, weight_incr, weight_blue_incr, weight_sub_band_incr, i_direct.p, flux_direct_part.p, flux_total_part.p, actinic_flux_part.p, i_direct_part.p, radiance_part.p, photolysis_part.p, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, k_abs_layer.p, photol.p, sph, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, dimen.nd_channel, nd_abs, nd_esft_term);
    if (l_tile) {
      if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
        if (control.l_spherical_solar) {
          { const int _e154 = n_profile;
          for (l = 1; l <= _e154; ++l) {
            flux_direct_ground_part(l) = sph.allsky.flux_direct(l, (n_layer + 1));
          } }
        } else {
          { const int _e155 = n_profile;
          for (l = 1; l <= _e155; ++l) {
            flux_direct_ground_part(l) = flux_direct_part(l, n_layer);
          } }
        }
      }
      augment_tiled_radiance(control, spectrum, radout, i_band, iex, iex_minor.p, n_point_tile, n_tile, list_tile.p, l_initial_channel_tile.p, weight_incr, weight_blue_incr, weight_sub_band_incr, rho_alb_tile.p, flux_direct_ground_part.p, &flux_total_part(1, ((2 * n_layer) + 2)), planck.flux_tile.p, &planck.flux(1, n_layer), nd_flux_profile, nd_point_tile, nd_tile, nd_brdf_basis_fnc, dimen.nd_channel, nd_abs);
    }
  } }
}

}  // namespace lfric::physics
