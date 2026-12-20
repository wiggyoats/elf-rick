// eigenvalue_tri (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void eigenvalue_tri(int n_matrix, int n_in, double* d_p, double* e_p, double tol, int n_max_iteration, int nd_matrix);

}  // namespace lfric::physics
