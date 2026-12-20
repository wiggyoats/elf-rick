// diags_2d_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void diags_2d_assign(std::string parent_name, lg l_count_diags, diags_2d_type& diags_2d, V1<diag_list_type> parent_list_v, int& parent_i_diag);
void diags_2d_compute_means(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, lg l_down, diags_2d_type& diags_2d, float* fields_2d_p);

}  // namespace lfric::physics::cm
