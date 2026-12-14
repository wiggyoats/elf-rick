// um_ukca_init (support/um_ukca_init_mod.f90): the chemistry time step, then for glomap_mode dust_and_clim
// aerosol_ukca_dust_only_init (UKCA set-up with the two-mode insoluble dust scheme), or for full UKCA
// (glomap_mode ukca, or a chemistry scheme) ukca_init (ukca_setup, the field and emission lists).
#pragma once

#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::uk {

// ncells_ukca: the cells of one aerosol_ukca call (mesh%get_last_edge_cell()); timestep: the model time step (s).
// Runs once; a configuration that is not aerosol = um with dust_and_clim does nothing.
void um_ukca_init(const lfric::NamelistFile& nml, int ncells_ukca, double timestep);
void um_ukca_init_dust_only(const lfric::NamelistFile& nml, int ncells_ukca, double timestep);  // the same

// StratTrop (chem_scheme 'strattrop', glomap_mode ukca): sets the tracer list ukca_tracer_names returns without running
// the UKCA set-up (um_ukca_init refuses StratTrop until its chemistry is ported), so that convection carries the
// chemistry tracers as the Fortran does.
void um_ukca_init_strattrop_tracers(const lfric::NamelistFile& nml);

// ukca_get_tracer_varlist: the names of UKCA's transported tracers (trailing blanks removed); false when UKCA has
// none (its error code is not 0)
bool ukca_tracer_names(std::vector<std::string>& names);

}  // namespace lfric::physics::uk
