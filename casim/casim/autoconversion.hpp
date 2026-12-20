// Port of CASIM autoconversion.f90 (module autoconversion): cloud -> rain autoconversion, routine raut.
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

// raut (autoconversion.f90)
void raut(int ixy_inner, double dt, V2<double> qfields, V2<double> cffields, V2<double> aerofields,
          V2<process_rate> procs, V2<process_rate> aerosol_procs);

}  // namespace lfric::physics::casim
