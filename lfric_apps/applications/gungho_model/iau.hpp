// The incremental analysis update (IAU) of lfric_atm: increments read from files and added to the model state, as
// iau_main_alg and update_iau_alg do. Ported: the analysis increments (wet or dry density), the modes 'instantaneous',
// 'time_window' and 'time_mixed', iau_pc2, the control-pert increments (iau_use_pertinc), additive inflation and bias
// correction (iau_use_addinf, iau_use_bcorr), each with its tendency form, the multifile reads (iau_ainc_multifile and the
// iau_*_io instances), iau_use_level_one_temp, and the land-surface and SST increments (iau_surf, iau_sst). See
// gungho_model.cpp and iau.cpp for what is refused (outerloop, several ranks, iau_ts_start > 1).
#pragma once

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

// create_iau_fields and the read of initialise_model_data: reads the increments of the files (iau_path, the first files of the
// pert, additive inflation and bias correction collections, the surface and SST files).
void iau_initialise(Model& model);

// gungho_driver's initialise: with iau_mode 'instantaneous' or 'time_mixed' the analysis increments are added to the initial
// state, then the land-surface and SST increments.
void iau_initial_update(Model& model);

// iau_main_alg, at the start of a step (after the LBC update; the multifile reads of the step come first): adds the weighted
// increments of the collections that are active.
void iau_step(Model& model, int timestep);

}  // namespace gungho_model
