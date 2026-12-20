// casim_init: the `if (microphysics_casim)` block of support/um_physics_init_mod.f90 (plus the inputs that
// feed it), as an idempotent init for the C++ port: the UM-side inputs are set (mphys_inputs_mod,
// casim_switches, casdiags, microphysics_config_mod::casim_cdnc_opt ...), then casim_set_dependent_switches,
// set_mphys_switches and mphys_init (its=ite=jts=jte=kts=1, kte = number_of_layers, l_tendency=false).
// casim_activation fixed, or arg (Abdul-Razzak and Ghan, from the UKCA GLOMAP aerosol).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::casim {

void casim_init(const lfric::NamelistFile& nml);

}  // namespace lfric::physics::casim
