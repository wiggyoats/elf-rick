// Port of CASIM snow_autoconversion.f90 (module snow_autoconversion).
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

// saut (snow_autoconversion.f90)
void saut(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields, V2<process_rate> procs);

}  // namespace lfric::physics::casim
