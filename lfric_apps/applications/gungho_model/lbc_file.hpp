// Lateral boundary conditions read from a file (lbc_option 'um2lfric_file'), as lfric_atm's init_lbcs_file_alg and
// update_lbcs_file_alg make them: the file's theta, exner, h_wind, upward_wind, q, qcl, qcf and qrain on the "lbc" time axis
// (interpolated between records at the model date), the horizontal wind combined into lbc_u (times dA), the mixing ratios
// from the specific humidities, the density and Exner pressure from hydrostatic balance on the LBC region, and the wind on
// the boundary. See lbc_file.cpp.
#pragma once

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

// init_lbcs_file_alg (at the initialisation clock): reads the file's first records and fills the fields of model.lam, which
// lam_initialise has created.
void lbc_file_initialise(Model& model);

// update_lbcs_file_alg, at the start of a model step (the clock has ticked to the step's end date): the time axis steps,
// populates the fields, and they are processed again.
void lbc_file_update(Model& model, int timestep);

}  // namespace gungho_model
