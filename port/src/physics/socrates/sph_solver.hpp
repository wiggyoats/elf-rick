// sph_solver (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void sph_solver(int n_profile, int n_layer, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double* cg_coeff_p, double* uplm_zero_p, int* ia_sph_mm_p, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, int isolir, lg l_scale_solar, double* adjust_solar_ke_p, double* i_direct_p, double* mu_0_p, double* uplm_sol_p, double* diff_planck_p, double* flux_inc_down_p, lg l_ir_source_quad, double* diff_planck_2_p, double* tau_p, double* omega_p, double* phase_fnc_p, double* phase_fnc_solar_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, double* d_planck_flux_surface_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* flux_direct_p, double* flux_total_p, double* radiance_mono_p, double* photolysis_p, int nd_profile, int nd_layer, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_red_eigensystem, int nd_sph_equation, int nd_sph_diagonal, int nd_sph_cf_weight, int nd_sph_u_range, int nd_viewing_level, int nd_direction);

}  // namespace lfric::physics
