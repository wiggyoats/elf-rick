// monochromatic_radiance_sph (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void monochromatic_radiance_sph(int& ierr, strctrl& control, int n_profile, int n_layer, int n_order_phase, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, lg l_rescale, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* zen_0_p, double* flux_inc_down_p, double* i_direct_p, double* d_planck_flux_surface_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, str_ss_prop& ss_prop, int i_cloud, int n_cloud_top, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* flux_direct_p, double* flux_total_p, double* radiance_p, double* j_radiance_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction);

}  // namespace lfric::physics
