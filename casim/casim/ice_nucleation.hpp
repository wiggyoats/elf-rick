// Port of CASIM ice_nucleation.f90 (module ice_nucleation; only routine: inuc).
// Ported: iopt_inuc = 1 (Cooper, default), 2 (Meyers), 3 (Fletcher). The dust based options (4-10) and
// l_process throw. The optional aerosol_procs is a pointer (nullptr when absent); it is only used with l_process.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

// inuc (ice_nucleation.f90)
void inuc(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields, V2<double> cffields,
          V2<process_rate> procs, V1<aerosol_phys> dustphys, V1<aerosol_active> aeroact, V1<aerosol_active> dustliq,
          const V2<process_rate>* aerosol_procs = nullptr);

}  // namespace lfric::physics::casim
