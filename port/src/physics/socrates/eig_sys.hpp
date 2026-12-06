// eig_sys (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void eig_sys(int n_profile, int ls_trunc, int ms, int n_red_eigensystem, double* cg_coeff_p, double* sqs_p, double* mu_p, double* eig_vec_p, int nd_profile, int nd_red_eigensystem, int nd_max_order);

}  // namespace lfric::physics
