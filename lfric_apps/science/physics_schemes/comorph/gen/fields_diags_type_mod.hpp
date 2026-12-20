// fields_diags_type_mod (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void fields_diags_assign(std::string parent_name, lg l_count_diags, dom_type& doms, fields_diags_type& fields_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag, int& i_super, lg* l_mean_p);

}  // namespace lfric::physics::cm
