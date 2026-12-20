// bl_diags_mod (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void alloc_bl_expl(strnewbldiag& bl_diag, lg l_apply_diag);
void dealloc_bl_expl(strnewbldiag& bl_diag);

}  // namespace lfric::physics::hoc
