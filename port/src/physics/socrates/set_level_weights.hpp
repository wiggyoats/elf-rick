// set_level_weights (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void set_level_weights(int i, int n_profile, int ls_trunc, int ms, int n_red_eigensystem, double* cg_coeff_p, double* mu_p, double* eig_vec_p, int isolir, double* z_sol_p, double* mu_0_p, double* q_0_p, lg l_ir_source_quad, double* q_1_p, double* upm_c_p, int* k_sol_p, double* tau_p, double* sqs2_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, lg& l_assign, int& i_assign_level, double* c_ylm_p, double* weight_u_p, int nd_profile, int nd_viewing_level, int nd_max_order, int nd_red_eigensystem, int nd_sph_cf_weight);

}  // namespace lfric::physics
