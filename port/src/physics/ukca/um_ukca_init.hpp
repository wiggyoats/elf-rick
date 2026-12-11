// um_ukca_init (support/um_ukca_init_mod.f90) for glomap_mode dust_and_clim: the chemistry time step, then
// aerosol_ukca_dust_only_init (UKCA set-up with the two-mode insoluble dust scheme, field lists, emissions).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::uk {

// ncells_ukca: the cells of one aerosol_ukca call (mesh%get_last_edge_cell()); timestep: the model time step (s).
// Runs once; a configuration that is not aerosol = um with dust_and_clim does nothing.
void um_ukca_init_dust_only(const lfric::NamelistFile& nml, int ncells_ukca, double timestep);

}  // namespace lfric::physics::uk
