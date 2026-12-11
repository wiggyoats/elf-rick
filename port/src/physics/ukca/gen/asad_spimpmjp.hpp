// asad_spimpmjp (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_spimpmjp(int& exit_code, int ix, int jy, int nlev, int n_points, int location, int& solver_iter);
void forward_euler(int n_points, double* f_p, double* f_initial_p, double f_min, int* nonzero_map_p, double* spfj_p);
void calc_residual_error(int n_points, double& residual_error, double* g_f_p, double f_min);
void calc_error_norm(int n_points, double& error_norm, double* f_p, double* f_incr_p, double f_min);

}  // namespace lfric::physics::uk
