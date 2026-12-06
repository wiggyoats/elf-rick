// sph_matrix_solver (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void sph_matrix_solver(int n_matrix, int n_step, int n_block, double* a_p, double* b_p, double* x_p, int nd_matrix, int nd_equation, int nd_diagonal);

}  // namespace lfric::physics
