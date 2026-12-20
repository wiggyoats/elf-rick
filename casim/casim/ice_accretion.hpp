// Port of CASIM ice_accretion.f90 (module ice_accretion; routine iacc).
// The optional params_snow is a pointer (nullptr when absent). l_process (aerosol processing) and l_rp2_casim throw.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

// iacc (ice_accretion.f90)
void iacc(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, const hydro_params& params_X, const hydro_params& params_Y,
          const hydro_params& params_Z, V2<double> qfields, V2<double> cffields, V2<process_rate> procs,
          V1<lg> l_sigevap, V1<aerosol_active> aeroact, V1<aerosol_active> dustliq, V2<process_rate> aerosol_procs,
          const hydro_params* params_snow = nullptr);

}  // namespace lfric::physics::casim
