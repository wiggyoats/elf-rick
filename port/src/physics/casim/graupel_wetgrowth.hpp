// Port of CASIM graupel_wetgrowth.f90 (module graupel_wetgrowth).
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

// wetgrowth (graupel_wetgrowth.f90)
void wetgrowth(int ixy_inner, int nz, V1<lg> l_Tcold, V2<double> qfields, V2<double> cffields, V2<process_rate> procs,
               V1<lg> l_sigevap);

}  // namespace lfric::physics::casim
