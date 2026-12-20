// genesis_diags_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void genesis_diags_assign(lg l_count_diags, genesis_diags_type& genesis_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag);

}  // namespace lfric::physics::cm
