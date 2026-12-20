// cmpr_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void cmpr_alloc(cmpr_type& cmpr, int n_points);
void cmpr_copy(cmpr_type& cmpr_in, cmpr_type& cmpr_out);
void cmpr_merge(cmpr_type& cmpr_a, cmpr_type& cmpr_b, cmpr_type& cmpr_m, int* index_ic_a_p, int* index_ic_b_p);
void cmpr_dealloc(cmpr_type& cmpr);

}  // namespace lfric::physics::cm
