// solve_band_random_overlap (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/solve_band_random_overlap.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/gas_optical_properties.hpp"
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

// solve_band_random_overlap (solve_band_random_overlap.f90 lines 30-918)
void solve_band_random_overlap(int& ierr, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, strbound& bound, strout& radout, int i_band, int n_profile, int n_layer, double* d_mass_p, int i_angular_integration, int i_2stream, int n_order_phase, lg l_rescale, int n_order_gauss, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double& accuracy_adaptive, double& euler_factor, int i_sph_algorithm, int i_sph_mode, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, int i_scatter_method, int i_solver, int i_gas_overlap, int n_abs, int* index_abs_p, int* n_abs_esft_p, double* k_abs_layer_p, double* w_abs_esft_p, int isolir, double* zen_0_p, double* solar_irrad_p, strsphgeo& sph, strplanck& planck, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, lg l_tile, int n_point_tile, int n_tile, int* list_tile_p, double* rho_alb_tile_p, str_ss_prop& ss_prop, strqy* photol_p, lg* l_photol_only_p, lg l_cloud, int i_cloud, int n_cloud_top, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, lg* l_cloud_cmp_p, int* n_cloud_profile_p, int* i_cloud_profile_p, int* i_cloud_type_p, int nd_cloud_component, int i_cloud_representation, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* i_direct_p, lg& l_initial, lg* l_initial_band_p, lg* l_initial_channel_p, lg* l_initial_channel_tile_p, lg l_actinic, lg l_clear, int i_solver_clear, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_abs, int nd_esft_term, int nd_k_term_inner, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction, int nd_source_coeff, int nd_point_tile, int nd_tile) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_overlap_exact_major;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_cloud_mcica;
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
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOLVE_BAND_RANDOM_OVERLAP";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k_outer = uninit_value<int>();
  [[maybe_unused]] int k_inner = uninit_value<int>();
  [[maybe_unused]] int i_abs = uninit_value<int>();
  [[maybe_unused]] int iex = uninit_value<int>();
  [[maybe_unused]] int step = uninit_value<int>();
  [[maybe_unused]] int n_term = uninit_value<int>();
  [[maybe_unused]] int n_term_reduced = uninit_value<int>();
  [[maybe_unused]] int n_k_term_inner = uninit_value<int>();
  [[maybe_unused]] Fal<int, 2> i_esft_pointer;
  [[maybe_unused]] Fal<int, 1> i_term_reduced;
  [[maybe_unused]] Fal<double, 1> product_weight;
  [[maybe_unused]] Fal<double, 4> k_esft; k_esft.allocate(1, nd_profile, 1, nd_layer, 1, nd_abs, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 3> k_gas_abs; k_gas_abs.allocate(1, nd_profile, 1, nd_layer, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 1> d_planck_flux_surface; d_planck_flux_surface.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_direct; flux_inc_direct.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 1> flux_inc_down; flux_inc_down.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> dummy_ke; dummy_ke.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> flux_direct_part; flux_direct_part.allocate(1, nd_flux_profile, 0, nd_layer, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 1> flux_direct_ground_part; flux_direct_ground_part.allocate(1, nd_flux_profile);
  [[maybe_unused]] Fal<double, 3> flux_total_part; flux_total_part.allocate(1, nd_flux_profile, 1, ((2 * nd_layer) + 2), 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 3> actinic_flux_part; actinic_flux_part.allocate(1, nd_flux_profile, 1, nd_layer, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 3> flux_direct_clear_part; flux_direct_clear_part.allocate(1, nd_flux_profile, 0, nd_layer, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 3> flux_total_clear_part; flux_total_clear_part.allocate(1, nd_flux_profile, 1, ((2 * nd_layer) + 2), 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 3> actinic_flux_clear_part; actinic_flux_clear_part.allocate(1, nd_flux_profile, 1, nd_layer, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 3> i_direct_part; i_direct_part.allocate(1, nd_radiance_profile, 0, nd_layer, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 4> radiance_part; radiance_part.allocate(1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 3> photolysis_part; photolysis_part.allocate(1, nd_j_profile, 1, nd_viewing_level, 1, nd_k_term_inner);
  [[maybe_unused]] double weight_incr = uninit_value<double>();
  [[maybe_unused]] double weight_blue_incr = uninit_value<double>();
  [[maybe_unused]] double weight_sub_band_incr = uninit_value<double>();
  [[maybe_unused]] Fal<int, 1> iex_major_all;
  [[maybe_unused]] Fal<int, 2> iex_minor_all;
  [[maybe_unused]] Fal<int, 1> iex_major; iex_major.allocate(1, nd_k_term_inner);
  [[maybe_unused]] Fal<int, 2> iex_minor; iex_minor.allocate(1, nd_abs, 1, nd_k_term_inner);
  [[maybe_unused]] int index_subcol = uninit_value<int>();
  [[maybe_unused]] Fal<double, 3> contrib_funci_part; contrib_funci_part.allocate(1, nd_flux_profile, 1, nd_layer, 1, nd_k_term_inner);
  [[maybe_unused]] Fal<double, 3> contrib_funcf_part; contrib_funcf_part.allocate(1, nd_flux_profile, 1, nd_layer, 1, nd_k_term_inner);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  n_term = [&]() { const auto _v8 = fview(index_abs.sec<1>(RG(1, n_abs, 1))); int _acc = int(1); for (int _i1 = 1; _i1 <= _v8.ext[0]; ++_i1) { _acc = _acc * (n_abs_esft(_v8.at(_i1))); } return _acc; }();
  n_term_reduced = 0;
  i_term_reduced.allocate(1, n_term);
  i_esft_pointer.allocate(1, n_abs, 1, n_term);
  iex_major_all.allocate(1, n_term);
  iex_minor_all.allocate(1, n_abs, 1, n_term);
  product_weight.allocate(1, n_term);
  { const int _e9 = n_term;
  for (k = 1; k <= _e9; ++k) {
    { const int _e10 = n_abs;
    for (j = 1; j <= _e10; ++j) {
      i_abs = index_abs(j);
      step = (n_term / [&]() { const auto _v18 = fview(index_abs.sec<1>(RG(1, j, 1))); int _acc = int(1); for (int _i11 = 1; _i11 <= _v18.ext[0]; ++_i11) { _acc = _acc * (n_abs_esft(_v18.at(_i11))); } return _acc; }());
      i_esft_pointer(j, k) = (((((k - 1)) / step) % n_abs_esft(i_abs)) + 1);
      iex = i_esft_pointer(j, k);
      if ((j == 1)) {
        iex_major_all(k) = iex;
        iex_minor_all(j, k) = 0;
        product_weight(k) = w_abs_esft(iex, i_abs);
      } else if (((i_gas_overlap == ip_overlap_exact_major) && (j <= spectrum.gas.n_band_absorb(i_band)))) {
        iex_minor_all(j, k) = iex;
        product_weight(k) = (product_weight(k) * spectrum.map.weight_k_major(iex, i_abs, iex_major_all(k), i_band));
      } else {
        iex_minor_all(j, k) = 0;
        product_weight(k) = (product_weight(k) * w_abs_esft(iex, i_abs));
      }
    } }
    if ((product_weight(k) > 0.0)) {
      n_term_reduced = (n_term_reduced + 1);
      i_term_reduced(n_term_reduced) = k;
    }
  } }
  if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
    if ((isolir == ip_solar)) {
      if (control.l_spherical_solar) {
        { const int _e19 = n_profile;
        for (l = 1; l <= _e19; ++l) {
          d_planck_flux_surface(l) = 0.0e+00;
          flux_inc_down(l) = 0.0e+00;
          flux_inc_direct(l) = 0.0e+00;
        } }
      } else {
        { const int _e20 = n_profile;
        for (l = 1; l <= _e20; ++l) {
          d_planck_flux_surface(l) = 0.0e+00;
          flux_inc_down(l) = (solar_irrad(l) / zen_0(l));
          flux_inc_direct(l) = (solar_irrad(l) / zen_0(l));
        } }
      }
    } else if ((isolir == ip_infra_red)) {
      { const int _e21 = n_profile;
      for (l = 1; l <= _e21; ++l) {
        flux_inc_direct(l) = 0.0e+00;
        flux_inc_down(l) = (-planck.flux(l, 0));
        d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
      } }
      { const int _e22 = nd_k_term_inner;
      for (k_inner = 1; k_inner <= _e22; ++k_inner) {
        { const int _e23 = n_profile;
        for (l = 1; l <= _e23; ++l) {
          flux_direct_part(l, n_layer, k_inner) = 0.0e+00;
        } }
        if (l_clear) {
          { const int _e24 = n_profile;
          for (l = 1; l <= _e24; ++l) {
            flux_direct_clear_part(l, n_layer, k_inner) = 0.0e+00;
          } }
        }
      } }
    }
  } else if ((i_angular_integration == ip_spherical_harmonic)) {
    if ((isolir == ip_solar)) {
      { const int _e25 = n_profile;
      for (l = 1; l <= _e25; ++l) {
        flux_inc_down(l) = 0.0e+00;
      } }
      { const int _e26 = nd_k_term_inner;
      for (k_inner = 1; k_inner <= _e26; ++k_inner) {
        { const int _e27 = n_profile;
        for (l = 1; l <= _e27; ++l) {
          i_direct_part(l, 0, k_inner) = solar_irrad(l);
        } }
      } }
    } else {
      { const int _e28 = n_profile;
      for (l = 1; l <= _e28; ++l) {
        flux_inc_down(l) = (-planck.flux(l, 0));
        d_planck_flux_surface(l) = (planck.flux_ground(l) - planck.flux(l, n_layer));
      } }
    }
  }
  { const int _e29 = static_cast<int>(static_cast<int>(std::ceil((static_cast<double>(n_term_reduced) / nd_k_term_inner))));
  for (k_outer = 1; k_outer <= _e29; ++k_outer) {
    n_k_term_inner = std::min<int>(nd_k_term_inner, (n_term_reduced - (((k_outer - 1)) * nd_k_term_inner)));
    { const int _e30 = n_k_term_inner;
    for (k_inner = 1; k_inner <= _e30; ++k_inner) {
      k = ((((k_outer - 1)) * nd_k_term_inner) + k_inner);
      iex_major(k_inner) = iex_major_all(i_term_reduced(k));
      {
        const auto _l38 = fview(iex_minor.sec<1>(RG(iex_minor.lbound(1), iex_minor.ubound(1), 1), IX(k_inner)));
        for (int _i31 = 1; _i31 <= _l38.ext[0]; ++_i31)
          _l38.at(_i31) = 0;
      }
      { const int _e39 = n_abs;
      for (j = 1; j <= _e39; ++j) {
        iex_minor(j, k_inner) = iex_minor_all(j, i_term_reduced(k));
        i_abs = index_abs(j);
        if (l_photol_only(i_abs)) {
          {
            const auto _l47 = fview(k_esft.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(i_abs), IX(k_inner)));
            for (int _i41 = 1; _i41 <= _l47.ext[1]; ++_i41)
              for (int _i40 = 1; _i40 <= _l47.ext[0]; ++_i40)
                _l47.at(_i40, _i41) = 0.0;
          }
        } else {
          iex = i_esft_pointer(j, i_term_reduced(k));
          {
            const auto _l56 = fview(k_esft.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(i_abs), IX(k_inner)));
            const auto _v55 = fview(k_abs_layer.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(iex), IX(i_abs)));
            for (int _i49 = 1; _i49 <= _l56.ext[1]; ++_i49)
              for (int _i48 = 1; _i48 <= _l56.ext[0]; ++_i48)
                _l56.at(_i48, _i49) = _v55.at(_i48, _i49);
          }
        }
      } }
    } }
    gas_optical_properties(n_profile, n_layer, n_abs, n_k_term_inner, index_abs.p, k_esft.p, k_gas_abs.p, nd_profile, nd_layer, nd_abs, nd_k_term_inner);
    if ((i_cloud == ip_cloud_mcica)) {
      { const int _e57 = n_k_term_inner;
      for (k_inner = 1; k_inner <= _e57; ++k_inner) {
        mcica_sample(ierr, control, dimen, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, k_gas_abs.sec<2>(RG(k_gas_abs.lbound(1), k_gas_abs.ubound(1), 1), RG(k_gas_abs.lbound(2), k_gas_abs.ubound(2), 1), IX(k_inner)).p, false, dummy_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, l_cloud_cmp.p, n_cloud_profile.p, i_cloud_profile.p, i_cloud_type.p, nd_cloud_component, iex_major(k_inner), i_band, i_cloud_representation, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_part.sec<2>(RG(flux_direct_part.lbound(1), flux_direct_part.ubound(1), 1), RG(flux_direct_part.lbound(2), flux_direct_part.ubound(2), 1), IX(k_inner)).p, flux_total_part.sec<2>(RG(flux_total_part.lbound(1), flux_total_part.ubound(1), 1), RG(flux_total_part.lbound(2), flux_total_part.ubound(2), 1), IX(k_inner)).p, l_actinic, actinic_flux_part.sec<2>(RG(actinic_flux_part.lbound(1), actinic_flux_part.ubound(1), 1), RG(actinic_flux_part.lbound(2), actinic_flux_part.ubound(2), 1), IX(k_inner)).p, i_solver_clear, flux_direct_clear_part.sec<2>(RG(flux_direct_clear_part.lbound(1), flux_direct_clear_part.ubound(1), 1), RG(flux_direct_clear_part.lbound(2), flux_direct_clear_part.ubound(2), 1), IX(k_inner)).p, flux_total_clear_part.sec<2>(RG(flux_total_clear_part.lbound(1), flux_total_clear_part.ubound(1), 1), RG(flux_total_clear_part.lbound(2), flux_total_clear_part.ubound(2), 1), IX(k_inner)).p, actinic_flux_clear_part.sec<2>(RG(actinic_flux_clear_part.lbound(1), actinic_flux_clear_part.ubound(1), 1), RG(actinic_flux_clear_part.lbound(2), actinic_flux_clear_part.ubound(2), 1), IX(k_inner)).p, contrib_funci_part.sec<2>(RG(contrib_funci_part.lbound(1), contrib_funci_part.ubound(1), 1), RG(contrib_funci_part.lbound(2), contrib_funci_part.ubound(2), 1), IX(k_inner)).p, contrib_funcf_part.sec<2>(RG(contrib_funcf_part.lbound(1), contrib_funcf_part.ubound(1), 1), RG(contrib_funcf_part.lbound(2), contrib_funcf_part.ubound(2), 1), IX(k_inner)).p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff);
      } }
    } else {
      monochromatic_radiance(ierr, control, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, n_k_term_inner, k_gas_abs.p, false, dummy_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, i_direct_part.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, index_subcol, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_part.p, flux_total_part.p, l_actinic, actinic_flux_part.p, radiance_part.p, photolysis_part.p, l_clear, i_solver_clear, flux_direct_clear_part.p, flux_total_clear_part.p, actinic_flux_clear_part.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff, nd_k_term_inner);
    }
    { const int _e58 = n_k_term_inner;
    for (k_inner = 1; k_inner <= _e58; ++k_inner) {
      k = ((((k_outer - 1)) * nd_k_term_inner) + k_inner);
      weight_incr = (control.weight_band(i_band) * product_weight(i_term_reduced(k)));
      weight_sub_band_incr = control.weight_band(i_band);
      { const int _e59 = n_abs;
      for (j = 2; j <= _e59; ++j) {
        i_abs = index_abs(j);
        iex = i_esft_pointer(j, i_term_reduced(k));
        if ((iex_minor(j, k_inner) > 0)) {
          weight_sub_band_incr = (weight_sub_band_incr * spectrum.map.weight_k_major(iex_minor(j, k_inner), i_abs, iex_major(k_inner), i_band));
        } else {
          weight_sub_band_incr = (weight_sub_band_incr * w_abs_esft(iex, i_abs));
        }
      } }
      if (control.l_blue_flux_surf) weight_blue_incr = (spectrum.solar.weight_blue(i_band) * product_weight(i_term_reduced(k)));
      augment_radiance(control, spectrum, atm, bound, radout, i_band, iex_major(k_inner), iex_minor.sec<1>(RG(iex_minor.lbound(1), iex_minor.ubound(1), 1), IX(k_inner)).p, n_profile, n_layer, n_viewing_level, n_direction, l_clear, l_initial, l_initial_band.p, l_initial_channel.p, weight_incr, weight_blue_incr, weight_sub_band_incr, i_direct.p, flux_direct_part.sec<2>(RG(flux_direct_part.lbound(1), flux_direct_part.ubound(1), 1), RG(flux_direct_part.lbound(2), flux_direct_part.ubound(2), 1), IX(k_inner)).p, flux_total_part.sec<2>(RG(flux_total_part.lbound(1), flux_total_part.ubound(1), 1), RG(flux_total_part.lbound(2), flux_total_part.ubound(2), 1), IX(k_inner)).p, actinic_flux_part.sec<2>(RG(actinic_flux_part.lbound(1), actinic_flux_part.ubound(1), 1), RG(actinic_flux_part.lbound(2), actinic_flux_part.ubound(2), 1), IX(k_inner)).p, i_direct_part.sec<2>(RG(i_direct_part.lbound(1), i_direct_part.ubound(1), 1), RG(i_direct_part.lbound(2), i_direct_part.ubound(2), 1), IX(k_inner)).p, radiance_part.sec<3>(RG(radiance_part.lbound(1), radiance_part.ubound(1), 1), RG(radiance_part.lbound(2), radiance_part.ubound(2), 1), RG(radiance_part.lbound(3), radiance_part.ubound(3), 1), IX(k_inner)).p, photolysis_part.sec<2>(RG(photolysis_part.lbound(1), photolysis_part.ubound(1), 1), RG(photolysis_part.lbound(2), photolysis_part.ubound(2), 1), IX(k_inner)).p, flux_direct_clear_part.sec<2>(RG(flux_direct_clear_part.lbound(1), flux_direct_clear_part.ubound(1), 1), RG(flux_direct_clear_part.lbound(2), flux_direct_clear_part.ubound(2), 1), IX(k_inner)).p, flux_total_clear_part.sec<2>(RG(flux_total_clear_part.lbound(1), flux_total_clear_part.ubound(1), 1), RG(flux_total_clear_part.lbound(2), flux_total_clear_part.ubound(2), 1), IX(k_inner)).p, actinic_flux_clear_part.sec<2>(RG(actinic_flux_clear_part.lbound(1), actinic_flux_clear_part.ubound(1), 1), RG(actinic_flux_clear_part.lbound(2), actinic_flux_clear_part.ubound(2), 1), IX(k_inner)).p, k_abs_layer.p, photol.p, sph, contrib_funci_part.sec<2>(RG(contrib_funci_part.lbound(1), contrib_funci_part.ubound(1), 1), RG(contrib_funci_part.lbound(2), contrib_funci_part.ubound(2), 1), IX(k_inner)).p, contrib_funcf_part.sec<2>(RG(contrib_funcf_part.lbound(1), contrib_funcf_part.ubound(1), 1), RG(contrib_funcf_part.lbound(2), contrib_funcf_part.ubound(2), 1), IX(k_inner)).p, nd_profile, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, dimen.nd_channel, nd_abs, nd_esft_term);
      if (l_tile) {
        if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_ir_gauss)))) {
          if (control.l_spherical_solar) {
            { const int _e60 = n_profile;
            for (l = 1; l <= _e60; ++l) {
              flux_direct_ground_part(l) = sph.allsky.flux_direct(l, (n_layer + 1));
            } }
          } else {
            { const int _e61 = n_profile;
            for (l = 1; l <= _e61; ++l) {
              flux_direct_ground_part(l) = flux_direct_part(l, n_layer, k_inner);
            } }
          }
        }
        augment_tiled_radiance(control, spectrum, radout, i_band, iex_major(k_inner), iex_minor.sec<1>(RG(iex_minor.lbound(1), iex_minor.ubound(1), 1), IX(k_inner)).p, n_point_tile, n_tile, list_tile.p, l_initial_channel_tile.p, weight_incr, weight_blue_incr, weight_sub_band_incr, rho_alb_tile.p, flux_direct_ground_part.p, &flux_total_part(1, ((2 * n_layer) + 2), k_inner), planck.flux_tile.p, planck.flux.sec<1>(RG(planck.flux.lbound(1), planck.flux.ubound(1), 1), IX(n_layer)).p, nd_flux_profile, nd_point_tile, nd_tile, nd_brdf_basis_fnc, dimen.nd_channel, nd_abs);
      }
    } }
  } }
  product_weight.deallocate();
  iex_minor_all.deallocate();
  iex_major_all.deallocate();
  i_esft_pointer.deallocate();
  i_term_reduced.deallocate();
}

}  // namespace lfric::physics
