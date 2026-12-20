// draft_diags_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void draft_diags_assign(std::string parent_name, lg l_count_diags, draft_diags_type& draft_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag);
void draft_diags_compute_means(int n_conv_types, int n_conv_layers, int max_points, int ij_first, int ij_last, draft_diags_type& draft_diags, draft_diags_super_type& draft_diags_super);
void draft_diags_scaling(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, float* draft_scaling_p, draft_diags_type& draft_diags, draft_diags_super_type& draft_diags_super);

}  // namespace lfric::physics::cm
