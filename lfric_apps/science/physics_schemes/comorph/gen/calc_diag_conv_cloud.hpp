// calc_diag_conv_cloud (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void zero_diag_conv_cloud(int ij_0, int ij_1, int k, cmpr_type* cmpr_any_p, cloudfracs_type& cloudfracs);
void calc_diag_conv_cloud(int n_updraft_layers, int n_dndraft_layers, int n_points_super, int n_fields_tot, cmpr_type* cmpr_any_p, int k, int ij_first, int ij_last, int* index_ic_p, V3<res_source_type> updraft_res_source_v, V3<res_source_type> updraft_fallback_res_source_v, V3<res_source_type> dndraft_res_source_v, V3<res_source_type> dndraft_fallback_res_source_v, int* lb_p_p, int* ub_p_p, double* pressure_p, float* fields_k_p, cloudfracs_type& cloudfracs);

}  // namespace lfric::physics::cm
