// mass_rearrange_calc (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void mass_rearrange_calc(cmpr_type& cmpr_add, int& n_points_incr_k2, int* index_ic_incr_k2_p, int ij_first, int ij_last, int* ij_p, float* layer_mass_k2_p, float* layer_mass_k2_added_p, float* layer_mass_k_p, float* frac_k2_from_k_p);

}  // namespace lfric::physics::cm
