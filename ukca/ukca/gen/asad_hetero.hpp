// asad_hetero (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_hetero(int n_points, double* cld_f_p, double* cld_l_p, double* rc_het_p, double* h_plus_1d_arr_p);

}  // namespace lfric::physics::uk
