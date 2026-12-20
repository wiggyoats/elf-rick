// calc_cape (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_cape(int n_points, float* sublevs_p, int* i_next_p, lg* l_within_bl_p, int* index_ij_p, int ij_first, int ij_last, float* fields_2d_p);

}  // namespace lfric::physics::cm
