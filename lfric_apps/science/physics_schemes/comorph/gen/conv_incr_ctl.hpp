// conv_incr_ctl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void conv_incr_ctl(int n_updraft_layers, int n_dndraft_layers, int max_points, int ij_first, int ij_last, int n_fields_tot, cmpr_type* cmpr_any_p, V3<res_source_type> updraft_res_source_v, V3<res_source_type> updraft_fallback_res_source_v, V3<res_source_type> dndraft_res_source_v, V3<res_source_type> dndraft_fallback_res_source_v, int* lb_p_p, int* ub_p_p, double* pressure_p, double* layer_mass_p, fields_type& fields, cloudfracs_type& cloudfracs, comorph_diags_type& comorph_diags);

}  // namespace lfric::physics::cm
