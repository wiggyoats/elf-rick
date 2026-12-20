// brent_dekker_mod (convection/comorph/util/brent_dekker_mod.f90), hand-ported: the root finder takes a
// function f_of_x (the Fortran procedure argument).
#pragma once

#include "physics/comorph/cm_rt.hpp"

namespace lfric::physics::cm {

using f_of_x_t = void (*)(int nc, int n_points, int n_real_sca, int n_real_arr, float* args_real_sca,
                          float* args_real_arr, float* x, float* f);

void brent_dekker_solve(int n_points, int n_real_sca, int n_real_arr, float* args_real_sca_p, float* args_real_arr_p,
                        f_of_x_t f_of_x, int n_iter, float tolerance, int i_check_converge, float* x_a_p, float* f_a_p,
                        float* x_b_p, float* f_b_p, float* x_out_p);

}  // namespace lfric::physics::cm
