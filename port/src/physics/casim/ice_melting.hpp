// ice_melting (ice_melting.f90): module ice_melting, routine melting.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

void melting(int ixy_inner, double dt, int nz, const hydro_params& params, V2<double> qfields, V2<double> cffields,
             V2<process_rate> procs, V1<lg> l_sigevap, V1<aerosol_active> aeroice, V1<aerosol_active> dustact,
             V2<process_rate> aerosol_procs);

}  // namespace lfric::physics::casim
