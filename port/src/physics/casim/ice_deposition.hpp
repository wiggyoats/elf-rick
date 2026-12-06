// ice_deposition (ice_deposition.f90): module ice_deposition, public idep.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

namespace ice_deposition {
inline bool l_latenteffects = false;
}

void idep(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, const hydro_params& params, V2<double> qfields,
          V2<double> cffields, V2<process_rate> procs, V1<aerosol_active> dustact, V1<aerosol_active> aeroice,
          V2<process_rate> aerosol_procs);

}  // namespace lfric::physics::casim
