// Port of CASIM accretion.f90 (module accretion): accretion of cloud water by rain, routine racw.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"  // hydro_params

namespace lfric::physics::casim {

// racw (accretion.f90)
void racw(int ixy_inner, double dt, V2<double> qfields, V2<double> cffields, V2<double> aerofields,
          V2<process_rate> procs, const hydro_params& params, V2<process_rate> aerosol_procs);

}  // namespace lfric::physics::casim
