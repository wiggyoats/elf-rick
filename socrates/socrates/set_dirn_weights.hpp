// set_dirn_weights (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void set_dirn_weights(int n_profile, int ms, int ls_trunc, double* up_lm_p, int n_direction, double* mu_v_p, double* azim_factor_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int i, int n_red_eigensystem, double* mu_p, double* eig_vec_p, int isolir, double* z_sol_p, double* mu_0_p, lg l_ir_source_quad, double* diff_planck_p, double* upm_c_p, int* k_sol_p, double* tau_p, double* omega_p, double* phase_fnc_p, double* weight_u_p, double* radiance_p, int nd_profile, int nd_layer, int nd_direction, int nd_viewing_level, int nd_red_eigensystem, int nd_max_order);

}  // namespace lfric::physics
