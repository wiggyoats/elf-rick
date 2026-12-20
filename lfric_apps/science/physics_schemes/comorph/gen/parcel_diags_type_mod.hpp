// parcel_diags_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void parcel_diags_assign(std::string parent_name, lg l_count_diags, dom_type& doms, parcel_diags_type& parcel_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag);
void parcel_diags_copy(int n_fields_tot, parcel_diags_type& parcel_diags, parcel_type& parcel, float* pressure_p, float* diags_super_p);

}  // namespace lfric::physics::cm
