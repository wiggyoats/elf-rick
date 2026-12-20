// add_res_source (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void add_res_source(int n_points_super, int n_points_res, int n_fields_tot, int ij_first, int ij_last, int* index_ic_k_p, cmpr_type& res_source_cmpr, float* res_source_super_p, float* res_source_fields_p, float* fields_k_super_p, float* layer_mass_k_p);

}  // namespace lfric::physics::cm
