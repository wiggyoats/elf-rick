// tilepts_jls (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void tilepts(int land_pts, double* frac_p, int* surft_pts_p, int* surft_index_p, lg* l_lice_point_p, lg* l_lice_surft_p);

}  // namespace lfric::physics::uk
