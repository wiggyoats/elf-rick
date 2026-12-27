// diags_super_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void diags_super_alloc(int n_points, int n_diags, diags_super_type& diags_super);
void diags_super_init_zero(int n_diags, diags_super_type& diags_super);
void diags_super_combine(int n_diags_super, lg* l_weight_p, int* index_ic_p, diags_super_type& diags_super_a, diags_super_type& diags_super_m);
void diags_super_compute_means(int n_conv_types, int n_conv_layers, int max_points, int ij_first, int ij_last, int n_diags, int n_diags_super, lg* l_weight_p, diag_list_type* diag_list_p, diags_super_type* diags_super_p, fields_diags_type* fields_diags1_p, fields_diags_type* fields_diags2_p);
void diags_super_scaling(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, float* draft_scaling_p, int n_diags_super, lg* l_weight_p, diags_super_type* diags_super_p);

}  // namespace lfric::physics::cm
