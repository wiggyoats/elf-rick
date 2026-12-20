// band_solver (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void band_solver(int n_matrix, int n_equation, int iu, int il, double* a_p, double* b_p, double* x_p, double* rho_p, int nd_matrix, int nd_diagonal, int nd_equation);

}  // namespace lfric::physics
