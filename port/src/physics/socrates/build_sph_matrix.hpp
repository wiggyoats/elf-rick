// build_sph_matrix (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void build_sph_matrix(int i_sph_algorithm, double euler_factor, int n_profile, int n_layer, int ls_trunc, int ms, int n_red_eigensystem, double* cg_coeff_p, double* kappa_p, double* up_lm_p, int isolir, double* i_direct_p, double* mu_0_p, double* uplm_sol_p, double* azim_factor_p, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_down_inc_p, double* tau_p, double* omega_p, double* phase_fnc_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, double* cgk_p, double* d_planck_flux_surface_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* mu_v_p, double* a_p, double* b_p, double* c_ylm_p, double* weight_u_p, double* radiance_p, int nd_profile, int nd_radiance_profile, int nd_layer, int nd_viewing_level, int nd_direction, int nd_max_order, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_red_eigensystem, int nd_sph_equation, int nd_sph_diagonal, int nd_sph_cf_weight, int nd_sph_u_range);

}  // namespace lfric::physics
