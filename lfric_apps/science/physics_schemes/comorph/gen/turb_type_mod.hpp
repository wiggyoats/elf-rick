// turb_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void turb_nullify(turb_type& turb);
void turb_list_make(turb_type& turb);
void turb_check_bad_values(turb_type& turb, std::string where_string);
void turb_check_consistent(turb_type& turb);
void turb_list_clear(turb_type& turb);

}  // namespace lfric::physics::cm
