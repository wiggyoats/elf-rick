// homogeneous_freezing (homogeneous_freezing.f90): module homogeneous, public ihom_rain, ihom_droplets.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

void ihom_rain(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields, V1<lg> l_sigevap,
               V1<aerosol_active> aeroact, V1<aerosol_active> dustliq, V2<process_rate> procs,
               V2<process_rate> aerosol_procs);
void ihom_droplets(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields,
                   V1<aerosol_active> aeroact, V1<aerosol_active> dustliq, V2<process_rate> procs,
                   V2<process_rate> aerosol_procs);

}  // namespace lfric::physics::casim
