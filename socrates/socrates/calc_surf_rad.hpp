// calc_surf_rad (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void calc_surf_rad(int n_profile, int n_layer, double* tau_p, int ms, int ls_trunc, double euler_factor, int isolir, double* i_direct_surf_p, double* mu_0_p, double* d_planck_flux_surface_p, int n_brdf_basis_fnc, int ls_brdf_trunc, double* f_brdf_p, double* rho_alb_p, double* brdf_sol_p, double* brdf_hemi_p, double* cgk_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* mu_v_p, double* up_lm_p, double* azim_factor_p, int n_red_eigensystem, double* eig_vec_p, double* theta_p, double* source_base_p, double* radiance_p, double* weight_u_p, int nd_profile, int nd_layer, int nd_direction, int nd_viewing_level, int nd_red_eigensystem, int nd_max_order, int nd_brdf_basis_fnc, int nd_brdf_trunc);

}  // namespace lfric::physics
