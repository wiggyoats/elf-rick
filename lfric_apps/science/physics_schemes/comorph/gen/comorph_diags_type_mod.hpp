// comorph_diags_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void comorph_diags_assign(lg l_count_diags, comorph_diags_type& comorph_diags);
void comorph_diags_dealloc(comorph_diags_type& comorph_diags);

}  // namespace lfric::physics::cm
