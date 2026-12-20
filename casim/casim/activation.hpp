// Port of CASIM activation.f90 (module activation): cloud droplet activation, routine activate.
// Only iopt_act = fixed number (iopt_act not in 1..5) is ported; the aerosol-based options throw.
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

// activate (activation.f90). The V1 arrays carry no extent: dnccn_all and dmac_all have aero_index%nccn elements,
// dnccnd_all and dmad_all have aero_index%nin elements (as allocated in condevp_initialise).
void activate(double dt, double cloud_mass, double cloud_number, double w, double rho, double& dnumber,
              double& dmac, double T, double p, double cfliq, double cfliq_old, const aerosol_phys& aerophys,
              const aerosol_chem& aerochem, const aerosol_active& aeroact, const aerosol_phys& dustphys,
              const aerosol_chem& dustchem, const aerosol_active& dustliq, V1<double> dnccn_all,
              V1<double> dmac_all, double& dnumber_d, double& dmass_d, V1<double> dnccnd_all,
              V1<double> dmad_all, double& smax, double& ait_cdnc, double& accum_cdnc, double& tot_cdnc,
              double& activated_arg, double& activated_cloud);

}  // namespace lfric::physics::casim
