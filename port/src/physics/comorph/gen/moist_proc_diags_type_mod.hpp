// moist_proc_diags_type_mod (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void moist_proc_diags_assign(std::string parent_name, lg l_count_diags, dom_type& doms, moist_proc_diags_type& moist_proc_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag, int& i_super);

}  // namespace lfric::physics::cm
