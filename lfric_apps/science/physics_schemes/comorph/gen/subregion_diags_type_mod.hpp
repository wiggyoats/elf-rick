// subregion_diags_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void subregion_diags_assign(std::string region_name, lg l_count_diags, subregion_diags_type& subregion_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag, int& i_super);

}  // namespace lfric::physics::cm
