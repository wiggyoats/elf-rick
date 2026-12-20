// ukca_fdiss (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_fdiss(int n_points, double qcl_min, double* t_p, double* p_p, double* qcl_p, double* fdiss_p, double* h_plus_1d_arr_p);

}  // namespace lfric::physics::uk
