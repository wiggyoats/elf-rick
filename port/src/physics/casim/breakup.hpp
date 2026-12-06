// breakup (breakup.f90): snow breakup. Fortran: module breakup, public ice_breakup.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"

namespace lfric::physics::casim {

void ice_breakup(int nz, V1<lg> l_Tcold, const hydro_params& params, V2<double> qfields, V2<process_rate> procs);

}  // namespace lfric::physics::casim
