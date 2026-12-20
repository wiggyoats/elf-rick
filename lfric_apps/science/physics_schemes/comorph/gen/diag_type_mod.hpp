// diag_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void diag_assign(std::string diag_name, lg l_count_diags, dom_type& doms, diag_type& diag, V1<diag_list_type> list_v, int& i_diag, int& i_super, int* i_field_p);

}  // namespace lfric::physics::cm
