// mcica_sample (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/mcica_sample.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/circumsolar_fraction.hpp"
#include "physics/socrates/monochromatic_radiance.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// mcica_sample (mcica_sample.f90 lines 31-945)
void mcica_sample(int& ierr, strctrl& control, strdim& dimen, stratm& atm, strcld& cld, strbound& bound, int n_profile, int n_layer, double* d_mass_p, int i_angular_integration, int i_2stream, lg l_rescale, int n_order_gauss, int n_order_phase, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, int i_scatter_method, int i_solver, double* k_gas_abs_p, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, strplanck& planck, double* zen_0_p, double* flux_inc_direct_p, double* flux_inc_down_p, double* d_planck_flux_surface_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, strsphgeo& sph, str_ss_prop& ss_prop, lg l_cloud, int i_cloud, int n_cloud_top, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, lg* l_cloud_cmp_p, int* n_cloud_profile_p, int* i_cloud_profile_p, int* i_cloud_type_p, int nd_cloud_component, int iex, int i_band, int i_cloud_representation, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* flux_direct_p, double* flux_total_p, lg l_actinic, double* actinic_flux_p, int i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, double* actinic_flux_clear_p, double* contrib_funci_part_p, double* contrib_funcf_part_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction, int nd_source_coeff) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_cloud_homogen;
  using rad_pcf::ip_cloud_ice_water;
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_no_scatter_abs;
  using rad_pcf::ip_no_scatter_ext;
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> d_mass(d_mass_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_radiance_profile, 1, nd_sph_coeff);
  Fa<double, 2> k_gas_abs(k_gas_abs_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> zen_0(zen_0_p, 1, nd_profile);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, nd_brdf_basis_fnc);
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 3> brdf_sol(brdf_sol_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 3> brdf_hemi(brdf_hemi_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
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
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux(actinic_flux_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 2> flux_direct_clear(flux_direct_clear_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total_clear(flux_total_clear_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux_clear(actinic_flux_clear_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 2> contrib_funci_part(contrib_funci_part_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 2> contrib_funcf_part(contrib_funcf_part_p, 1, nd_flux_profile, 1, nd_layer);
  constexpr int n_k_term_inner_dummy = 1;
  constexpr int nd_k_term_inner_dummy = 1;
  constexpr double eps = std::numeric_limits<double>::epsilon();
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MCICA_SAMPLE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int index_subcol = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> i_direct_subcol; i_direct_subcol.allocate(1, nd_radiance_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_direct_subcol; flux_direct_subcol.allocate(1, nd_flux_profile, 0, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_total_subcol; flux_total_subcol.allocate(1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> actinic_flux_subcol; actinic_flux_subcol.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> flux_direct_sph; flux_direct_sph.allocate(1, nd_flux_profile, 0, (nd_layer + 1));
  [[maybe_unused]] Fal<double, 2> flux_direct_div; flux_direct_div.allocate(1, nd_flux_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> radiance_subcol; radiance_subcol.allocate(1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  [[maybe_unused]] Fal<double, 2> photolysis_subcol; photolysis_subcol.allocate(1, nd_j_profile, 1, nd_viewing_level);
  [[maybe_unused]] double subcol_k_inv = uninit_value<double>();
  [[maybe_unused]] lg l_clear_calc = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  { const int _e1 = (cld.first_subcol_k(i_band, (iex + 1)) - 1);
  for (m = cld.first_subcol_k(i_band, iex); m <= _e1; ++m) {
    index_subcol = (m % dimen.nd_subcol_req);
    if ((index_subcol == 0)) index_subcol = dimen.nd_subcol_req;
    index_subcol = cld.subcol_reorder(index_subcol);
    subcol_k_inv = (1.0e+00 / cld.subcol_k(i_band, iex));
    if ((m == cld.first_subcol_k(i_band, iex))) {
      l_clear_calc = true;
    } else {
      l_clear_calc = false;
    }
    { const auto _c2 = i_cloud_representation;
    if (_c2 == ip_cloud_ice_water || _c2 == ip_cloud_combine_ice_water) {
      if (((control.l_avg_phase_fnc || ((i_scatter_method == ip_no_scatter_abs))) || ((i_scatter_method == ip_no_scatter_ext)))) {
        { const int _e3 = cld.n_condensed;
        for (k = 1; k <= _e3; ++k) {
          if (l_cloud_cmp(k)) {
            { const int _e4 = n_layer;
            for (i = n_cloud_top; i <= _e4; ++i) {
              { const int _e5 = n_cloud_profile(i);
              for (ll = 1; ll <= _e5; ++ll) {
                l = i_cloud_profile(ll, i);
                ss_prop.k_grey_tot(l, i, i_cloud_type(k)) = (ss_prop.k_grey_tot(l, i, 0) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                ss_prop.k_ext_scat(l, i, i_cloud_type(k)) = (ss_prop.k_ext_scat(l, i, 0) + (ss_prop.k_ext_scat_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
              } }
            } }
          }
        } }
      } else {
        if (l_rescale) {
          { const int _e6 = cld.n_condensed;
          for (k = 1; k <= _e6; ++k) {
            if (l_cloud_cmp(k)) {
              { const int _e7 = n_layer;
              for (i = n_cloud_top; i <= _e7; ++i) {
                { const int _e8 = n_cloud_profile(i);
                for (ll = 1; ll <= _e8; ++ll) {
                  l = i_cloud_profile(ll, i);
                  ss_prop.k_grey_tot(l, i, i_cloud_type(k)) = (ss_prop.k_grey_tot(l, i, 0) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  ss_prop.k_ext_scat(l, i, i_cloud_type(k)) = (ss_prop.k_ext_scat(l, i, 0) + (ss_prop.k_ext_scat_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  ss_prop.forward_scatter(l, i, i_cloud_type(k)) = (ss_prop.forward_scatter_no_cloud(l, i) + (ss_prop.forward_scatter_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  { const int _e9 = n_order_phase;
                  for (ls = 1; ls <= _e9; ++ls) {
                    ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) = ((((ss_prop.phase_fnc_no_cloud(l, i, ls) + (ss_prop.phase_fnc_cloud_comp(l, i, ls, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k)))) - ss_prop.forward_scatter(l, i, i_cloud_type(k)))) / fmax2((ss_prop.k_ext_scat(l, i, i_cloud_type(k)) - ss_prop.forward_scatter(l, i, i_cloud_type(k))), eps));
                  } }
                  ss_prop.forward_scatter(l, i, i_cloud_type(k)) = (ss_prop.forward_scatter(l, i, i_cloud_type(k)) / fmax2(ss_prop.k_ext_scat(l, i, i_cloud_type(k)), eps));
                } }
              } }
            }
          } }
        } else {
          { const int _e10 = cld.n_condensed;
          for (k = 1; k <= _e10; ++k) {
            if (l_cloud_cmp(k)) {
              { const int _e11 = n_layer;
              for (i = n_cloud_top; i <= _e11; ++i) {
                { const int _e12 = n_cloud_profile(i);
                for (ll = 1; ll <= _e12; ++ll) {
                  l = i_cloud_profile(ll, i);
                  ss_prop.k_grey_tot(l, i, i_cloud_type(k)) = (ss_prop.k_grey_tot(l, i, 0) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  ss_prop.k_ext_scat(l, i, i_cloud_type(k)) = (ss_prop.k_ext_scat(l, i, 0) + (ss_prop.k_ext_scat_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  { const int _e13 = n_order_phase;
                  for (ls = 1; ls <= _e13; ++ls) {
                    ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) = (((ss_prop.phase_fnc_no_cloud(l, i, ls) + (ss_prop.phase_fnc_cloud_comp(l, i, ls, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))))) / fmax2(ss_prop.k_ext_scat(l, i, i_cloud_type(k)), eps));
                  } }
                } }
              } }
            }
          } }
        }
      }
    }
    else if (_c2 == ip_cloud_homogen || _c2 == ip_cloud_combine_homogen) {
      { const int _e14 = cld.n_cloud_type;
      for (k = 1; k <= _e14; ++k) {
        { const int _e15 = n_layer;
        for (i = n_cloud_top; i <= _e15; ++i) {
          { const int _e16 = n_profile;
          for (l = 1; l <= _e16; ++l) {
            ss_prop.k_grey_tot(l, i, k) = ss_prop.k_grey_tot(l, i, 0);
            ss_prop.k_ext_scat(l, i, k) = ss_prop.k_ext_scat(l, i, 0);
          } }
        } }
      } }
      if ((!control.l_avg_phase_fnc)) {
        { const int _e17 = cld.n_cloud_type;
        for (k = 1; k <= _e17; ++k) {
          { const int _e18 = n_layer;
          for (i = n_cloud_top; i <= _e18; ++i) {
            { const int _e19 = n_order_phase;
            for (ls = 1; ls <= _e19; ++ls) {
              { const int _e20 = n_profile;
              for (l = 1; l <= _e20; ++l) {
                ss_prop.phase_fnc(l, i, ls, k) = ss_prop.phase_fnc_no_cloud(l, i, ls);
              } }
            } }
          } }
        } }
        if (l_rescale) {
          { const int _e21 = cld.n_cloud_type;
          for (k = 1; k <= _e21; ++k) {
            { const int _e22 = n_layer;
            for (i = n_cloud_top; i <= _e22; ++i) {
              { const int _e23 = n_profile;
              for (l = 1; l <= _e23; ++l) {
                ss_prop.forward_scatter(l, i, k) = ss_prop.forward_scatter_no_cloud(l, i);
              } }
            } }
          } }
        }
      }
      if (control.l_avg_phase_fnc) {
        { const int _e24 = cld.n_condensed;
        for (k = 1; k <= _e24; ++k) {
          if (l_cloud_cmp(k)) {
            { const int _e25 = n_layer;
            for (i = n_cloud_top; i <= _e25; ++i) {
              { const int _e26 = n_cloud_profile(i);
              for (ll = 1; ll <= _e26; ++ll) {
                l = i_cloud_profile(ll, i);
                ss_prop.k_grey_tot(l, i, i_cloud_type(k)) = (ss_prop.k_grey_tot(l, i, i_cloud_type(k)) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                ss_prop.k_ext_scat(l, i, i_cloud_type(k)) = (ss_prop.k_ext_scat(l, i, i_cloud_type(k)) + (ss_prop.k_ext_scat_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
              } }
            } }
          }
        } }
      } else {
        if (l_rescale) {
          { const int _e27 = cld.n_condensed;
          for (k = 1; k <= _e27; ++k) {
            if (l_cloud_cmp(k)) {
              { const int _e28 = n_layer;
              for (i = n_cloud_top; i <= _e28; ++i) {
                { const int _e29 = n_cloud_profile(i);
                for (ll = 1; ll <= _e29; ++ll) {
                  l = i_cloud_profile(ll, i);
                  ss_prop.k_grey_tot(l, i, i_cloud_type(k)) = (ss_prop.k_grey_tot(l, i, i_cloud_type(k)) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  ss_prop.k_ext_scat(l, i, i_cloud_type(k)) = (ss_prop.k_ext_scat(l, i, i_cloud_type(k)) + (ss_prop.k_ext_scat_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  ss_prop.forward_scatter(l, i, i_cloud_type(k)) = (ss_prop.forward_scatter(l, i, i_cloud_type(k)) + (ss_prop.forward_scatter_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  { const int _e30 = n_order_phase;
                  for (ls = 1; ls <= _e30; ++ls) {
                    ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) = (ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) + (ss_prop.phase_fnc_cloud_comp(l, i, ls, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  } }
                } }
              } }
            }
          } }
        } else {
          { const int _e31 = cld.n_condensed;
          for (k = 1; k <= _e31; ++k) {
            if (l_cloud_cmp(k)) {
              { const int _e32 = n_layer;
              for (i = n_cloud_top; i <= _e32; ++i) {
                { const int _e33 = n_cloud_profile(i);
                for (ll = 1; ll <= _e33; ++ll) {
                  l = i_cloud_profile(ll, i);
                  ss_prop.k_grey_tot(l, i, i_cloud_type(k)) = (ss_prop.k_grey_tot(l, i, i_cloud_type(k)) + (ss_prop.k_ext_tot_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  ss_prop.k_ext_scat(l, i, i_cloud_type(k)) = (ss_prop.k_ext_scat(l, i, i_cloud_type(k)) + (ss_prop.k_ext_scat_cloud_comp(l, i, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  { const int _e34 = n_order_phase;
                  for (ls = 1; ls <= _e34; ++ls) {
                    ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) = (ss_prop.phase_fnc(l, i, ls, i_cloud_type(k)) + (ss_prop.phase_fnc_cloud_comp(l, i, ls, k) * cld.c_sub(l, i, index_subcol, i_cloud_type(k))));
                  } }
                } }
              } }
            }
          } }
        }
      }
      if ((!control.l_avg_phase_fnc)) {
        if (l_rescale) {
          { const int _e35 = cld.n_cloud_type;
          for (k = 1; k <= _e35; ++k) {
            { const int _e36 = n_layer;
            for (i = n_cloud_top; i <= _e36; ++i) {
              { const int _e37 = n_cloud_profile(i);
              for (ll = 1; ll <= _e37; ++ll) {
                l = i_cloud_profile(ll, i);
                { const int _e38 = n_order_phase;
                for (ls = 1; ls <= _e38; ++ls) {
                  ss_prop.phase_fnc(l, i, ls, k) = (((ss_prop.phase_fnc(l, i, ls, k) - ss_prop.forward_scatter(l, i, k))) / fmax2((ss_prop.k_ext_scat(l, i, k) - ss_prop.forward_scatter(l, i, k)), eps));
                } }
                ss_prop.forward_scatter(l, i, k) = (ss_prop.forward_scatter(l, i, k) / fmax2(ss_prop.k_ext_scat(l, i, k), eps));
              } }
              if ((control.i_direct_tau == ip_direct_csr_scaling)) {
                circumsolar_fraction(n_cloud_profile(i), i_cloud_profile.sec<1>(RG(i_cloud_profile.lbound(1), i_cloud_profile.ubound(1), 1), IX(i)).p, control.half_angle, ss_prop.phase_fnc.sec<1>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), IX(i), IX(1), IX(k)).p, ss_prop.forward_scatter_csr.sec<1>(RG(ss_prop.forward_scatter_csr.lbound(1), ss_prop.forward_scatter_csr.ubound(1), 1), IX(i), IX(k)).p, nd_profile);
              }
            } }
          } }
        } else {
          { const int _e39 = cld.n_cloud_type;
          for (k = 1; k <= _e39; ++k) {
            { const int _e40 = n_layer;
            for (i = n_cloud_top; i <= _e40; ++i) {
              { const int _e41 = n_cloud_profile(i);
              for (ll = 1; ll <= _e41; ++ll) {
                l = i_cloud_profile(ll, i);
                { const int _e42 = n_order_phase;
                for (ls = 1; ls <= _e42; ++ls) {
                  ss_prop.phase_fnc(l, i, ls, k) = (ss_prop.phase_fnc(l, i, ls, k) / fmax2(ss_prop.k_ext_scat(l, i, k), eps));
                } }
              } }
            } }
          } }
        }
      }
    }
    else {
      cmessage = "Cloud representation not compatible with MCICA";
      ierr = i_err_fatal;
      throw std::runtime_error("mcica_sample: error exit (ereport): " + ftrim(cmessage));
    }
    }
    monochromatic_radiance(ierr, control, atm, cld, bound, n_profile, n_layer, d_mass.p, i_angular_integration, i_2stream, l_rescale, n_order_gauss, n_order_phase, ms_min, ms_max, i_truncation, ls_local_trunc.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, i_scatter_method, i_solver, n_k_term_inner_dummy, k_gas_abs.p, l_scale_solar, adjust_solar_ke.p, isolir, planck, zen_0.p, flux_inc_direct.p, flux_inc_down.p, i_direct_subcol.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, sph, ss_prop, l_cloud, i_cloud, n_cloud_top, index_subcol, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct_subcol.p, flux_total_subcol.p, l_actinic, actinic_flux_subcol.p, radiance_subcol.p, photolysis_subcol.p, l_clear_calc, i_solver_clear, flux_direct_clear.p, flux_total_clear.p, actinic_flux_clear.p, contrib_funci_part.p, contrib_funcf_part.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_cloud_type, nd_region, nd_overlap_coeff, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_viewing_level, nd_direction, nd_source_coeff, nd_k_term_inner_dummy);
    if ((m == cld.first_subcol_k(i_band, iex))) {
      if ((isolir == ip_solar)) {
        { const int _e43 = n_layer;
        for (k = 0; k <= _e43; ++k) {
          { const int _e44 = n_profile;
          for (j = 1; j <= _e44; ++j) {
            flux_direct(j, k) = flux_direct_subcol(j, k);
          } }
        } }
        if (control.l_spherical_solar) {
          { const int _e45 = (n_layer + 1);
          for (k = 0; k <= _e45; ++k) {
            { const int _e46 = n_profile;
            for (j = 1; j <= _e46; ++j) {
              flux_direct_sph(j, k) = sph.allsky.flux_direct(j, k);
            } }
          } }
          { const int _e47 = n_layer;
          for (k = 1; k <= _e47; ++k) {
            { const int _e48 = n_profile;
            for (j = 1; j <= _e48; ++j) {
              flux_direct_div(j, k) = sph.allsky.flux_direct_div(j, k);
            } }
          } }
        }
      }
      { const int _e49 = ((2 * n_layer) + 2);
      for (k = 1; k <= _e49; ++k) {
        { const int _e50 = n_profile;
        for (j = 1; j <= _e50; ++j) {
          flux_total(j, k) = flux_total_subcol(j, k);
        } }
      } }
      if (l_actinic) {
        { const int _e51 = n_layer;
        for (k = 1; k <= _e51; ++k) {
          { const int _e52 = n_profile;
          for (j = 1; j <= _e52; ++j) {
            actinic_flux(j, k) = actinic_flux_subcol(j, k);
          } }
        } }
      }
    } else {
      if ((isolir == ip_solar)) {
        { const int _e53 = n_layer;
        for (k = 0; k <= _e53; ++k) {
          { const int _e54 = n_profile;
          for (j = 1; j <= _e54; ++j) {
            flux_direct(j, k) = (flux_direct(j, k) + flux_direct_subcol(j, k));
          } }
        } }
        if (control.l_spherical_solar) {
          { const int _e55 = (n_layer + 1);
          for (k = 0; k <= _e55; ++k) {
            { const int _e56 = n_profile;
            for (j = 1; j <= _e56; ++j) {
              flux_direct_sph(j, k) = (flux_direct_sph(j, k) + sph.allsky.flux_direct(j, k));
            } }
          } }
          { const int _e57 = n_layer;
          for (k = 1; k <= _e57; ++k) {
            { const int _e58 = n_profile;
            for (j = 1; j <= _e58; ++j) {
              flux_direct_div(j, k) = (flux_direct_div(j, k) + sph.allsky.flux_direct_div(j, k));
            } }
          } }
        }
      }
      { const int _e59 = ((2 * n_layer) + 2);
      for (k = 1; k <= _e59; ++k) {
        { const int _e60 = n_profile;
        for (j = 1; j <= _e60; ++j) {
          flux_total(j, k) = (flux_total(j, k) + flux_total_subcol(j, k));
        } }
      } }
      if (l_actinic) {
        { const int _e61 = n_layer;
        for (k = 1; k <= _e61; ++k) {
          { const int _e62 = n_profile;
          for (j = 1; j <= _e62; ++j) {
            actinic_flux(j, k) = (actinic_flux(j, k) + actinic_flux_subcol(j, k));
          } }
        } }
      }
    }
  } }
  if ((isolir == ip_solar)) {
    { const int _e63 = n_layer;
    for (k = 0; k <= _e63; ++k) {
      { const int _e64 = n_profile;
      for (j = 1; j <= _e64; ++j) {
        flux_direct(j, k) = (flux_direct(j, k) * subcol_k_inv);
        flux_direct(j, k) = ((cld.frac_cloudy(j) * flux_direct(j, k)) + ((((1.0 - cld.frac_cloudy(j))) * flux_direct_clear(j, k))));
      } }
    } }
    if (control.l_spherical_solar) {
      { const int _e65 = (n_layer + 1);
      for (k = 0; k <= _e65; ++k) {
        { const int _e66 = n_profile;
        for (j = 1; j <= _e66; ++j) {
          sph.allsky.flux_direct(j, k) = (((cld.frac_cloudy(j) * flux_direct_sph(j, k)) * subcol_k_inv) + ((((1.0 - cld.frac_cloudy(j))) * sph.clear.flux_direct(j, k))));
        } }
      } }
      { const int _e67 = n_layer;
      for (k = 1; k <= _e67; ++k) {
        { const int _e68 = n_profile;
        for (j = 1; j <= _e68; ++j) {
          sph.allsky.flux_direct_div(j, k) = (((cld.frac_cloudy(j) * flux_direct_div(j, k)) * subcol_k_inv) + ((((1.0 - cld.frac_cloudy(j))) * sph.clear.flux_direct_div(j, k))));
        } }
      } }
    }
  }
  { const int _e69 = ((2 * n_layer) + 2);
  for (k = 1; k <= _e69; ++k) {
    { const int _e70 = n_profile;
    for (j = 1; j <= _e70; ++j) {
      flux_total(j, k) = (flux_total(j, k) * subcol_k_inv);
      flux_total(j, k) = (((cld.frac_cloudy(j) * flux_total(j, k))) + ((((1.0 - cld.frac_cloudy(j))) * flux_total_clear(j, k))));
    } }
  } }
  if (l_actinic) {
    { const int _e71 = n_layer;
    for (k = 1; k <= _e71; ++k) {
      { const int _e72 = n_profile;
      for (j = 1; j <= _e72; ++j) {
        actinic_flux(j, k) = (actinic_flux(j, k) * subcol_k_inv);
        actinic_flux(j, k) = ((cld.frac_cloudy(j) * actinic_flux(j, k)) + (((1.0 - cld.frac_cloudy(j))) * actinic_flux_clear(j, k)));
      } }
    } }
  }
}

}  // namespace lfric::physics
