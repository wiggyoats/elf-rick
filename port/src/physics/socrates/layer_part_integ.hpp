// layer_part_integ (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void layer_part_integ(int n_profile, int ls_trunc, int ms, int n_red_eigensystem, double* cg_coeff_p, double* mu_p, double* eig_vec_p, double* theta_p, int isolir, double* i_direct_top_p, double* mu_0_p, double* uplm_sol_p, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* tau_p, double* sqs2_p, double* source_top_p, double* source_bottom_p, double* upm_c_p, int* k_sol_p, double* z_sol_p, double* q_0_p, double* q_1_p, int nd_profile, int nd_max_order, int nd_red_eigensystem);

}  // namespace lfric::physics
