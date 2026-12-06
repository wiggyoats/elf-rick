// adjust_deposition (adjust_deposition.f90): module adjust_deposition, public adjust_dep.
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

void adjust_dep(int nz, V1<lg> l_Tcold, V2<process_rate> procs);

}  // namespace lfric::physics::casim
