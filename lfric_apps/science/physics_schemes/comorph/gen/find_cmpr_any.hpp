// find_cmpr_any (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void find_cmpr_any(int n_updraft_layers, int n_dndraft_layers, int ij_first, int ij_last, V3<res_source_type> updraft_res_source_v, V3<res_source_type> updraft_fallback_res_source_v, V3<res_source_type> dndraft_res_source_v, V3<res_source_type> dndraft_fallback_res_source_v, cmpr_type* cmpr_any_p);

}  // namespace lfric::physics::cm
