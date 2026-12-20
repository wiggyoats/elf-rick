// Port of CASIM evaporation.f90 (module evaporation): rain evaporation, routine revp.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

// revp (evaporation.f90)
void revp(int ixy_inner, double dt, int nz, V2<double> qfields, V2<double> cffields, V1<aerosol_phys> aerophys,
          V1<aerosol_chem> aerochem, V1<aerosol_active> aeroact, V1<aerosol_active> dustliq,
          V2<process_rate> procs, V2<process_rate> aerosol_procs, V1<lg> l_sigevap);

}  // namespace lfric::physics::casim
