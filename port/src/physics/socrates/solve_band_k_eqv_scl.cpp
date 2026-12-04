// solve_band_k_eqv_scl (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solve_band_k_eqv_scl.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/diffusivity_factor.hpp"
#include "physics/socrates/vectlib_mod.hpp"
#include "physics/socrates/monochromatic_gas_flux.hpp"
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
  using rad_pcf::ip_no_scatter_abs;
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
      throw std::runtime_error("solve_band_k_eqv_scl: lines 599-611 not ported (not run in the reference cases)");
    }
    { const int _e3 = n_abs;
    for (j = 2; j <= _e3; ++j) {
      i_abs_band = index_abs(j);
      if (l_photol_only(i_abs_band)) continue;
      if (((n_abs_esft(i_abs_band) == 1) && control.l_spherical_solar)) {
        throw std::runtime_error("solve_band_k_eqv_scl: lines 625-630 not ported (not run in the reference cases)");
      }
      if (control.l_spherical_solar) {
        throw std::runtime_error("solve_band_k_eqv_scl: lines 635-649 not ported (not run in the reference cases)");
      } else {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          flux_gas(l, 0) = 1.0e+00;
          sum_flux(l, n_layer, j) = 0.0e+00;
        } }
        { const int _e5 = n_layer;
        for (i = 1; i <= _e5; ++i) {
          { const int _e6 = n_profile;
          for (l = 1; l <= _e6; ++l) {
            flux_gas(l, i) = 0.0e+00;
            sum_k_flux(l, i, j) = 0.0e+00;
          } }
        } }
      }
      {
        const auto _l15 = fview(k_min);
        const auto _v14 = fview(k_min);
        for (int _i8 = 1; _i8 <= _l15.ext[1]; ++_i8)
          for (int _i7 = 1; _i7 <= _l15.ext[0]; ++_i7)
            _l15.at(_i7, _i8) = std::numeric_limits<double>::max();
      }
      sum_weight = 0.0;
      { const int _e16 = n_abs_esft(i_abs_band);
      for (iex = 1; iex <= _e16; ++iex) {
        esft_weight = w_abs_esft(iex, i_abs_band);
        sum_weight = (sum_weight + esft_weight);
        if (control.l_spherical_solar) {
          throw std::runtime_error("solve_band_k_eqv_scl: lines 675-685 not ported (not run in the reference cases)");
        } else if ((i_angular_integration == ip_two_stream)) {
          { const int _e17 = n_profile;
          for (l = 1; l <= _e17; ++l) {
            flux_direct_term(l, 0) = esft_weight;
          } }
          { const int _e18 = n_layer;
          for (i = 1; i <= _e18; ++i) {
            { const int _e19 = n_profile;
            for (l = 1; l <= _e19; ++l) {
              temp(l) = (-((k_abs_layer(l, i, iex, i_abs_band) * d_mass(l, i)) * zen_0(l)));
            } }
            exp_v(n_profile, temp.p, temp_exp.p);
            { const int _e20 = n_profile;
            for (l = 1; l <= _e20; ++l) {
              flux_direct_term(l, i) = (flux_direct_term(l, (i - 1)) * temp_exp(l));
              flux_gas(l, i) = (flux_gas(l, i) + flux_direct_term(l, i));
            } }
          } }
        } else if ((i_angular_integration == ip_spherical_harmonic)) {
          throw std::runtime_error("solve_band_k_eqv_scl: lines 702-712 not ported (not run in the reference cases)");
        }
        if (control.l_spherical_solar) {
          throw std::runtime_error("solve_band_k_eqv_scl: lines 717-732 not ported (not run in the reference cases)");
        } else {
          { const int _e21 = n_layer;
          for (i = 1; i <= _e21; ++i) {
            { const int _e22 = n_profile;
            for (l = 1; l <= _e22; ++l) {
              sum_k_flux(l, i, j) = (sum_k_flux(l, i, j) + (k_abs_layer(l, i, iex, i_abs_band) * flux_direct_term(l, n_layer)));
              k_min(l, i) = fmin2(k_min(l, i), k_abs_layer(l, i, iex, i_abs_band));
            } }
          } }
          { const int _e23 = n_profile;
          for (l = 1; l <= _e23; ++l) {
            sum_flux(l, n_layer, j) = (sum_flux(l, n_layer, j) + flux_direct_term(l, n_layer));
          } }
        }
      } }
      if (control.l_spherical_solar) {
        throw std::runtime_error("solve_band_k_eqv_scl: lines 753-835 not ported (not run in the reference cases)");
      } else {
        { const int _e24 = n_layer;
        for (i = 1; i <= _e24; ++i) {
          { const int _e25 = n_profile;
          for (l = 1; l <= _e25; ++l) {
            if ((sum_flux(l, n_layer, j) > 0.0e+00)) {
              k_eqv(l, i) = (k_eqv(l, i) + (sum_k_flux(l, i, j) / sum_flux(l, n_layer, j)));
            } else {
              throw std::runtime_error("solve_band_k_eqv_scl: lines 845-845 not ported (not run in the reference cases)");
            }
            if ((flux_gas(l, (i - 1)) > 0.0e+00)) {
              adjust_solar_ke(l, i) = ((adjust_solar_ke(l, i) * flux_gas(l, i)) / flux_gas(l, (i - 1)));
            }
          } }
        } }
      }
    } }
    if (control.l_spherical_solar) {
      throw std::runtime_error("solve_band_k_eqv_scl: lines 868-892 not ported (not run in the reference cases)");
    } else if ((i_angular_integration == ip_two_stream)) {
      { const int _e26 = n_layer;
      for (i = 1; i <= _e26; ++i) {
        { const int _e27 = n_profile;
        for (l = 1; l <= _e27; ++l) {
          temp(l) = fmin2(((k_eqv(l, i) * d_mass(l, i)) * zen_0(l)), temp_max);
        } }
        exp_v(n_profile, temp.p, temp_exp.p);
        { const int _e28 = n_profile;
        for (l = 1; l <= _e28; ++l) {
          adjust_solar_ke(l, i) = (adjust_solar_ke(l, i) * temp_exp(l));
        } }
      } }
    } else if ((i_angular_integration == ip_spherical_harmonic)) {
      throw std::runtime_error("solve_band_k_eqv_scl: lines 904-912 not ported (not run in the reference cases)");
    }
  } else if ((isolir == ip_infra_red)) {
    if ((i_angular_integration == ip_two_stream)) {
      { const int _e29 = n_profile;
      for (l = 1; l <= _e29; ++l) {
        diffuse_albedo(l) = rho_alb(l, ip_surf_alb_diff);
      } }
    } else if ((i_angular_integration == ip_ir_gauss)) {
      throw std::runtime_error("solve_band_k_eqv_scl: lines 924-926 not ported (not run in the reference cases)");
    } else if ((i_angular_integration == ip_spherical_harmonic)) {
      throw std::runtime_error("solve_band_k_eqv_scl: lines 928-935 not ported (not run in the reference cases)");
    }
    { const int _e30 = n_layer;
    for (i = 1; i <= _e30; ++i) {
      { const int _e31 = n_profile;
      for (l = 1; l <= _e31; ++l) {
        k_eqv(l, i) = 0.0e+00;
        k_grey(l, i) = 0.0e+00;
      } }
    } }
    { const int _e32 = n_abs;
    for (j = 2; j <= _e32; ++j) {
      i_abs_band = index_abs(j);
      if (l_photol_only(i_abs_band)) continue;
      if (((n_abs_esft(i_abs_band) == 1) && control.l_grey_single)) {
        { const int _e33 = n_layer;
        for (i = 1; i <= _e33; ++i) {
          { const int _e34 = n_profile;
          for (l = 1; l <= _e34; ++l) {
            k_grey(l, i) = (k_grey(l, i) + k_abs_layer(l, i, 1, i_abs_band));
          } }
        } }
        continue;
      }
      { const int _e35 = ((2 * n_layer) + 2);
      for (i = 1; i <= _e35; ++i) {
        { const int _e36 = n_profile;
        for (l = 1; l <= _e36; ++l) {
          sum_flux(l, i, j) = 0.0e+00;
          sum_k_flux(l, i, j) = 0.0e+00;
        } }
      } }
      {
        const auto _l45 = fview(k_min);
        const auto _v44 = fview(k_min);
        for (int _i38 = 1; _i38 <= _l45.ext[1]; ++_i38)
          for (int _i37 = 1; _i37 <= _l45.ext[0]; ++_i37)
            _l45.at(_i37, _i38) = std::numeric_limits<double>::max();
      }
      { const int _e46 = n_abs_esft(i_abs_band);
      for (iex = 1; iex <= _e46; ++iex) {
        esft_weight = w_abs_esft(iex, i_abs_band);
        { const int _e47 = n_profile;
        for (l = 1; l <= _e47; ++l) {
          flux_inc_direct(l) = 0.0e+00;
          flux_inc_down(l) = (-planck.flux(l, 0));
          d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
        } }
        { const int _e48 = n_layer;
        for (i = 1; i <= _e48; ++i) {
          { const int _e49 = n_profile;
          for (l = 1; l <= _e49; ++l) {
            tau_gas(l, i) = (k_abs_layer(l, i, iex, i_abs_band) * d_mass(l, i));
            k_min(l, i) = fmin2(k_min(l, i), k_abs_layer(l, i, iex, i_abs_band));
          } }
        } }
        monochromatic_gas_flux(n_profile, n_layer, tau_gas.p, isolir, zen_0.p, flux_inc_direct.p, flux_inc_down.p, planck.diff.p, d_planck_flux_surface.p, diffuse_albedo.p, diffuse_albedo.p, diffusivity_factor_minor, flux_direct_term.p, flux_term.p, nd_profile, nd_layer);
        { const int _e50 = ((2 * n_layer) + 1);
        for (i = 2; i <= _e50; ++i) {
          { const int _e51 = n_profile;
          for (l = 1; l <= _e51; ++l) {
            sum_k_flux(l, i, j) = (sum_k_flux(l, i, j) + ((k_abs_layer(l, (i / 2), iex, i_abs_band) * esft_weight) * std::abs(flux_term(l, i))));
            sum_flux(l, i, j) = (sum_flux(l, i, j) + (esft_weight * std::abs(flux_term(l, i))));
          } }
        } }
      } }
      { const int _e52 = n_layer;
      for (i = 1; i <= _e52; ++i) {
        { const int _e53 = n_profile;
        for (l = 1; l <= _e53; ++l) {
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
  { const int _e54 = (n_cloud_top - 1);
  for (i = 1; i <= _e54; ++i) {
    { const int _e55 = n_profile;
    for (l = 1; l <= _e55; ++l) {      ss_prop.k_grey_tot_clr(l, i) = ((ss_prop.k_grey_tot_clr(l, i) + k_eqv(l, i)) + k_grey(l, i));
    } }
  } }
  { const int _e56 = n_layer;
  for (i = n_cloud_top; i <= _e56; ++i) {
    { const int _e57 = n_profile;
    for (l = 1; l <= _e57; ++l) {
      throw std::runtime_error("solve_band_k_eqv_scl: lines 1045-1046 not ported (not run in the reference cases)");
    } }
  } }
  if (l_cloud) {
    throw std::runtime_error("solve_band_k_eqv_scl: lines 1050-1057 not ported (not run in the reference cases)");
  }
  { const int _e58 = n_abs_esft(i_abs);
  for (iex = 1; iex <= _e58; ++iex) {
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
          throw std::runtime_error("solve_band_k_eqv_scl: lines 1083-1087 not ported (not run in the reference cases)");
        } else {
          { const int _e59 = n_profile;
          for (l = 1; l <= _e59; ++l) {
            d_planck_flux_surface(l) = 0.0e+00;
            flux_inc_down(l) = (solar_irrad(l) / zen_0(l));
            flux_inc_direct(l) = (solar_irrad(l) / zen_0(l));
          } }
        }
      } else if ((isolir == ip_infra_red)) {
        { const int _e60 = n_profile;
        for (l = 1; l <= _e60; ++l) {
          flux_inc_direct(l) = 0.0e+00;
          flux_direct_part(l, n_layer) = 0.0e+00;
          flux_inc_down(l) = (-planck.flux(l, 0));
          d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
        } }
        if (l_clear) {
          throw std::runtime_error("solve_band_k_eqv_scl: lines 1105-1107 not ported (not run in the reference cases)");
        }
      }
    } else if ((i_angular_integration == ip_spherical_harmonic)) {
      throw std::runtime_error("solve_band_k_eqv_scl: lines 1113-1124 not ported (not run in the reference cases)");
    }
    if (l_photol_only(i_abs)) {
      throw std::runtime_error("solve_band_k_eqv_scl: lines 1130-1134 not ported (not run in the reference cases)");
    } else {
      { const int _e61 = n_layer;
      for (i = 1; i <= _e61; ++i) {
        { const int _e62 = n_profile;
        for (l = 1; l <= _e62; ++l) {
          k_gas_abs(l, i) = k_abs_layer(l, i, iex, i_abs);
        } }
      } }
    }
    if ((i_cloud == ip_cloud_mcica)) {
      throw std::runtime_error("solve_band_k_eqv_scl: lines 1145-1213 not ported (not run in the reference cases)");
    } else {
      monochromatic_radiance(ierr, control, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, n_k_term_inner_dummy, k_gas_abs.p, true, adjust_solar_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, i_direct_part.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, iex, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_part.p, flux_total_part.p, l_actinic, actinic_flux_part.p, radiance_part.p, photolysis_part.p, l_clear, i_solver_clear, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff, nd_k_term_inner_dummy);
    }
    weight_incr = (control.weight_band(i_band) * esft_weight);
    weight_sub_band_incr = control.weight_band(i_band);
    {
      const auto _l70 = fview(iex_minor);
      for (int _i63 = 1; _i63 <= _l70.ext[0]; ++_i63)
        _l70.at(_i63) = 0;
    }
    if (control.l_blue_flux_surf) weight_blue_incr = (spectrum.solar.weight_blue(i_band) * esft_weight);
    augment_radiance(control, spectrum, atm, bound, radout, i_band, iex, iex_minor.p, n_profile, n_layer, n_viewing_level, n_direction, l_clear, l_initial, l_initial_band.p, l_initial_channel.p, weight_incr, weight_blue_incr, weight_sub_band_incr, i_direct.p, flux_direct_part.p, flux_total_part.p, actinic_flux_part.p, i_direct_part.p, radiance_part.p, photolysis_part.p, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, k_abs_layer.p, photol.p, sph, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, dimen.nd_channel, nd_abs, nd_esft_term);
    if (l_tile) {
      if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
        if (control.l_spherical_solar) {
          throw std::runtime_error("solve_band_k_eqv_scl: lines 1321-1324 not ported (not run in the reference cases)");
        } else {
          { const int _e71 = n_profile;
          for (l = 1; l <= _e71; ++l) {
            flux_direct_ground_part(l) = flux_direct_part(l, n_layer);
          } }
        }
      }
      augment_tiled_radiance(control, spectrum, radout, i_band, iex, iex_minor.p, n_point_tile, n_tile, list_tile.p, l_initial_channel_tile.p, weight_incr, weight_blue_incr, weight_sub_band_incr, rho_alb_tile.p, flux_direct_ground_part.p, &flux_total_part(1, ((2 * n_layer) + 2)), planck.flux_tile.p, &planck.flux(1, n_layer), nd_flux_profile, nd_point_tile, nd_tile, nd_brdf_basis_fnc, dimen.nd_channel, nd_abs);
    }
  } }
}

}  // namespace lfric::physics
