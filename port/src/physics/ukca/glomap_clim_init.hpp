// The GLOMAP climatology set-up of um_physics_init (aerosol = um with glomap_mode climatology, dust_and_clim
// or radaer_test): ukca_constants_setup, then glomap_clim_mode_setup_interface for the seven-mode
// sussbcocdu set-up (glomap_variables_climatology).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::uk {

// Idempotent; does nothing unless the configuration uses the climatology.
void glomap_clim_init(const lfric::NamelistFile& nml);

}  // namespace lfric::physics::uk
