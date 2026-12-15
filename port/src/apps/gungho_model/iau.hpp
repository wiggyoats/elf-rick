// The incremental analysis update (IAU) of lfric_atm: analysis increments read from a file and added to the model state, as
// iau_main_alg and update_iau_alg do. Ported: the analysis increments (iau_ainc) of a single file, with wet density
// increments, in the modes 'instantaneous' (added once to the initial state) and 'time_window' (added, weighted, over the
// steps of the window), with or without iau_pc2. See iau.cpp for what is refused.
#pragma once

#include "apps/gungho_model/gungho_model.hpp"

namespace gungho_model {

// create_iau_fields and the read of initialise_model_data: reads the increments of the file (iau_path).
void iau_initialise(Model& model);

// gungho_driver's initialise: with iau_mode 'instantaneous', the increments are added to the initial state.
void iau_initial_update(Model& model);

// iau_main_alg, at the start of a step (after the LBC update): adds the weighted increments inside the window.
void iau_step(Model& model, int timestep);

}  // namespace gungho_model
