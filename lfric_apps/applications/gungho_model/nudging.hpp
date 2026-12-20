// Nudging of theta and the wind towards a reference file (external_forcing theta_forcing and wind_forcing 'nudging'), as
// lfric_atm's nudging_alg_mod and create_nudging_fields_mod do: the file's T, U, V and LNSP on the "nudging" time axis
// (interpolated between records at the model date), interpolated in the vertical to the model's levels
// (nudging_ecmwf_vert_interp_kernel) and relaxed towards (newtonian_nudging_kernel). See nudging.cpp.
#pragma once

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

// create_nudging_fields and init_variable_fields at the end of gungho_init_fields: the time axis is set up and its first
// records read.
void nudging_initialise(Model& model);

// update_variable_fields at the start of a step (after the clock ticked and the LBCs were updated).
void nudging_update(Model& model, int timestep);

// external_forcing_alg's nudging: the theta and wind forcings (dtheta_forcing, du_forcing) of the step.
void nudging_forcing(Model& model, const lfric::Field& dtheta_forcing, const lfric::Field& du_forcing, double time_now);

}  // namespace gungho_model
