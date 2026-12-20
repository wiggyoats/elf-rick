// Port of CASIM condensation.f90 (module condensation): condensation / evaporation of cloud water.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

namespace condensation {
// module arrays (allocatable), sized in condevp_initialise: dnccn_all, dmac_all (aero_index%nccn),
// dnccnd_all, dmad_all (aero_index%nin)
inline A1<double> dnccn_all, dmac_all;
inline A1<double> dnccnd_all, dmad_all;
}  // namespace condensation

// condevp_initialise (condensation.f90)
void condevp_initialise();

// condevp_finalise (condensation.f90)
void condevp_finalise();

// condevp (condensation.f90). aerosol_procs is optional (nullptr when absent); the aerosol processing
// (l_process) is not ported (throws when entered).
void condevp(int ixy_inner, double dt, int nz, V2<double> qfields, V2<process_rate> procs,
             V1<aerosol_phys> aerophys, V1<aerosol_chem> aerochem, V1<aerosol_active> aeroact,
             V1<aerosol_phys> dustphys, V1<aerosol_chem> dustchem, V1<aerosol_active> dustliq,
             V2<process_rate>* aerosol_procs, V1<double> rhcrit_lev);

}  // namespace lfric::physics::casim
