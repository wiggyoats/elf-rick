// monochromatic_radiance (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/monochromatic_radiance.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/single_scattering_all.hpp"
#include "physics/socrates/rescale_tau_omega.hpp"
#include "physics/socrates/monochromatic_radiance_tseq.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// monochromatic_radiance (monochromatic_radiance.f90 lines 31-706)
void monochromatic_radiance(int& ierr, strctrl& control, stratm& atm, strcld& cld, strbound& bound, int n_profile, int n_layer, double* d_mass_p, int i_angular_integration, int i_2stream, lg l_rescale, int n_order_gauss, int n_order_phase, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, int i_scatter_method, int i_solver, int n_k_term_inner, double* k_gas_abs_p, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, strplanck& planck, double* zen_0_p, double* flux_inc_direct_p, double* flux_inc_down_p, double* i_direct_p, double* d_planck_flux_surface_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, strsphgeo& sph, str_ss_prop& ss_prop, lg l_cloud, int i_cloud, int n_cloud_top, int index_subcol, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* flux_direct_p, double* flux_total_p, lg l_actinic, double* actinic_flux_p, double* radiance_p, double* j_radiance_p, lg l_clear, int i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, double* actinic_flux_clear_p, double* contrib_funci_part_p, double* contrib_funcf_part_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction, int nd_source_coeff, int nd_k_term_inner) {
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_two_stream;
  Fa<double, 2> d_mass(d_mass_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_radiance_profile, 1, nd_sph_coeff);
  Fa<double, 3> k_gas_abs(k_gas_abs_p, 1, nd_profile, 1, nd_layer, 1, nd_k_term_inner);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> zen_0(zen_0_p, 1, nd_profile);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 3> i_direct(i_direct_p, 1, nd_radiance_profile, 0, nd_layer, 1, nd_k_term_inner);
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
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 3> direction(direction_p, 1, nd_radiance_profile, 1, nd_direction, 1, 2);
  Fa<double, 3> flux_direct(flux_direct_p, 1, nd_flux_profile, 0, nd_layer, 1, nd_k_term_inner);
  Fa<double, 3> flux_total(flux_total_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2), 1, nd_k_term_inner);
  Fa<double, 3> actinic_flux(actinic_flux_p, 1, nd_flux_profile, 1, nd_layer, 1, nd_k_term_inner);
  Fa<double, 4> radiance(radiance_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction, 1, nd_k_term_inner);
  Fa<double, 3> j_radiance(j_radiance_p, 1, nd_j_profile, 1, nd_viewing_level, 1, nd_k_term_inner);
  Fa<double, 3> flux_direct_clear(flux_direct_clear_p, 1, nd_flux_profile, 0, nd_layer, 1, nd_k_term_inner);
  Fa<double, 3> flux_total_clear(flux_total_clear_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2), 1, nd_k_term_inner);
  Fa<double, 3> actinic_flux_clear(actinic_flux_clear_p, 1, nd_flux_profile, 1, nd_layer, 1, nd_k_term_inner);
  Fa<double, 3> contrib_funci_part(contrib_funci_part_p, 1, nd_flux_profile, 1, nd_layer, 1, nd_k_term_inner);
  Fa<double, 3> contrib_funcf_part(contrib_funcf_part_p, 1, nd_flux_profile, 1, nd_layer, 1, nd_k_term_inner);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MONOCHROMATIC_RADIANCE";
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int i_n_term_inner = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> tau_clr_f;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_k_term_inner;
  for (i_n_term_inner = 1; i_n_term_inner <= _e1; ++i_n_term_inner) {
    single_scattering_all(i_scatter_method, n_profile, n_layer, d_mass.p, l_cloud, n_cloud_top, cld.n_cloud_type, ss_prop, k_gas_abs.sec<2>(RG(k_gas_abs.lbound(1), k_gas_abs.ubound(1), 1), RG(k_gas_abs.lbound(2), k_gas_abs.ubound(2), 1), IX(i_n_term_inner)).p, nd_profile, nd_layer, nd_layer_clr, id_ct);
    if ((((i_angular_integration == ip_two_stream)) || ((i_angular_integration == ip_spherical_harmonic)))) {
      if (l_rescale) {
        if ((control.i_direct_tau == ip_direct_csr_scaling)) {
          throw std::runtime_error("monochromatic_radiance: lines 477-491 not ported (not run in the reference cases)");
        } else if ((control.i_direct_tau == ip_direct_noscaling)) {
          throw std::runtime_error("monochromatic_radiance: lines 493-502 not ported (not run in the reference cases)");
        }
        rescale_tau_omega(n_profile, 1, (n_cloud_top - 1), ss_prop.tau_clr.p, ss_prop.omega_clr.p, ss_prop.forward_scatter_clr.p, nd_profile, nd_layer_clr, 1);
        rescale_tau_omega(n_profile, n_cloud_top, n_layer, ss_prop.tau.sec<2>(RG(ss_prop.tau.lbound(1), ss_prop.tau.ubound(1), 1), RG(ss_prop.tau.lbound(2), ss_prop.tau.ubound(2), 1), IX(0)).p, ss_prop.omega.sec<2>(RG(ss_prop.omega.lbound(1), ss_prop.omega.ubound(1), 1), RG(ss_prop.omega.lbound(2), ss_prop.omega.ubound(2), 1), IX(0)).p, ss_prop.forward_scatter.sec<2>(RG(ss_prop.forward_scatter.lbound(1), ss_prop.forward_scatter.ubound(1), 1), RG(ss_prop.forward_scatter.lbound(2), ss_prop.forward_scatter.ubound(2), 1), IX(0)).p, nd_profile, nd_layer, id_ct);
        if (l_cloud) {
          throw std::runtime_error("monochromatic_radiance: lines 518-544 not ported (not run in the reference cases)");
        }
      }
    }
    if (control.l_spherical_solar) {
      throw std::runtime_error("monochromatic_radiance: lines 554-555 not ported (not run in the reference cases)");
    }
    if ((i_angular_integration == ip_two_stream)) {
      monochromatic_radiance_tseq(ierr, control, cld, bound, n_profile, n_layer, i_2stream, i_solver, i_scatter_method, l_scale_solar, adjust_solar_ke.p, isolir, planck.diff.p, control.l_ir_source_quad, planck.diff_2.p, zen_0.p, flux_inc_direct.p, flux_inc_down.p, d_planck_flux_surface.p, rho_alb.p, sph, ss_prop, i_cloud, n_cloud_top, index_subcol, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, flux_direct.sec<2>(RG(flux_direct.lbound(1), flux_direct.ubound(1), 1), RG(flux_direct.lbound(2), flux_direct.ubound(2), 1), IX(i_n_term_inner)).p, flux_total.sec<2>(RG(flux_total.lbound(1), flux_total.ubound(1), 1), RG(flux_total.lbound(2), flux_total.ubound(2), 1), IX(i_n_term_inner)).p, l_actinic, actinic_flux.sec<2>(RG(actinic_flux.lbound(1), actinic_flux.ubound(1), 1), RG(actinic_flux.lbound(2), actinic_flux.ubound(2), 1), IX(i_n_term_inner)).p, l_clear, i_solver_clear, flux_direct_clear.sec<2>(RG(flux_direct_clear.lbound(1), flux_direct_clear.ubound(1), 1), RG(flux_direct_clear.lbound(2), flux_direct_clear.ubound(2), 1), IX(i_n_term_inner)).p, flux_total_clear.sec<2>(RG(flux_total_clear.lbound(1), flux_total_clear.ubound(1), 1), RG(flux_total_clear.lbound(2), flux_total_clear.ubound(2), 1), IX(i_n_term_inner)).p, actinic_flux_clear.sec<2>(RG(actinic_flux_clear.lbound(1), actinic_flux_clear.ubound(1), 1), RG(actinic_flux_clear.lbound(2), actinic_flux_clear.ubound(2), 1), IX(i_n_term_inner)).p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_column, nd_cloud_type, nd_region, nd_overlap_coeff, nd_source_coeff, nd_max_order);
    } else if ((i_angular_integration == ip_spherical_harmonic)) {
      throw std::runtime_error("monochromatic_radiance: lines 615-662 not ported (not run in the reference cases)");
    } else if ((i_angular_integration == ip_ir_gauss)) {
      throw std::runtime_error("monochromatic_radiance: lines 668-690 not ported (not run in the reference cases)");
    }
    if ((control.l_contrib_func || control.l_contrib_func_band)) {
      throw std::runtime_error("monochromatic_radiance: lines 696-699 not ported (not run in the reference cases)");
    }
  } }
}

}  // namespace lfric::physics
