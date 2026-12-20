// mass_rearrange (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void mass_rearrange(int n_points_super, int n_fields_tot, int ij_first, int ij_last, int* index_ic_p, cmpr_type& cmpr_any, int* lb_p_p, int* ub_p_p, double* pressure_p, float* fields_k_super_p, double* layer_mass_p, int k, int* k2_p, float* layer_mass_k_p, float* layer_mass_k2_added_p, ragged_super_type* fields_cmpr_p, comorph_diags_type& comorph_diags);

}  // namespace lfric::physics::cm
