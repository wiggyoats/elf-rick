// monochromatic_radiance (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void monochromatic_radiance(int& ierr, strctrl& control, stratm& atm, strcld& cld, strbound& bound, int n_profile, int n_layer, double* d_mass_p, int i_angular_integration, int i_2stream, lg l_rescale, int n_order_gauss, int n_order_phase, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, int i_scatter_method, int i_solver, int n_k_term_inner, double* k_gas_abs_p, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, strplanck& planck, double* zen_0_p, double* flux_inc_direct_p, double* flux_inc_down_p, double* i_direct_p, double* d_planck_flux_surface_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, strsphgeo& sph, str_ss_prop& ss_prop, lg l_cloud, int i_cloud, int n_cloud_top, int index_subcol, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* flux_direct_p, double* flux_total_p, lg l_actinic, double* actinic_flux_p, double* radiance_p, double* j_radiance_p, lg l_clear, int i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, double* actinic_flux_clear_p, double* contrib_funci_part_p, double* contrib_funcf_part_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction, int nd_source_coeff, int nd_k_term_inner);

}  // namespace lfric::physics
