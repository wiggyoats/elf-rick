// Checkpoint and restart of lfric_atm: ports of the persistor of gungho_model_mod (which fields go into a checkpoint file and
// in which order), of write_checkpoint (lfric_xios_write_mod) as gungho_init_fields' output_model_data calls it, and of the
// checkpoint-reading branches of gungho_init_fields. The file is XIOS's CF one: the port writes it through XIOS exactly as
// the Fortran does (the "_cf" domains and grids of the dictionary), and reads it through XIOS as the Fortran does
// (read_checkpoint's read_field_generic of "restart_<name>").
#pragma once

#include <string>
#include <vector>

#include "applications/gungho_model/gungho_model.hpp"
#include "components/lfric-xios/output.hpp"

namespace gungho_model {

// gungho_init_fields' prognostic_init_choice == init_option_checkpoint_dump: the initial state comes from a checkpoint file. Either
// a restart (checkpoint_read) or a new run whose start dump is a checkpoint (init_option 'checkpoint_dump').
bool starts_from_checkpoint(const Model& model);

// create_checkpoint_list: the steps a run writes checkpoints at (its checkpoint_times, and its last step with
// end_of_run_checkpoint), in order.
std::vector<int> checkpoint_steps(const Model& model);

// The name of a checkpoint file without its extension: checkpoint_stem_name, "_" and the step to ten digits.
std::string checkpoint_path(const Model& model, int step);
// The XIOS id of the file: the last part of the path.
std::string checkpoint_id(const Model& model, int step);

// The fields of a checkpoint in the order of the file: process_gungho_prognostics, the persistor's extra values, then
// process_physics_prognostics, each as the run's configuration selects it. A field the port does not hold stops the run.
std::vector<std::string> checkpoint_field_names(const Model& model);

// Adds the files of a run that writes checkpoints to the XIOS set-up (gungho_setup_io's init_gungho_files and the persistor).
void checkpoint_setup_output(const Model& model, lfric::io::XiosSetup& setup);
// Adds the file of a restart, or of the checkpoint dump, to the XIOS set-up (init_gungho_files' lfric_checkpoint_read) and the persistor's restart
// fields (restart_<name>, add_field with mode RESTARTING), when the run reads a checkpoint.
void checkpoint_setup_input(const Model& model, lfric::io::XiosSetup& setup);

// output_model_data's checkpoint branch: writes the checkpoint of this step, when it is one.
void write_checkpoint(Model& model, int timestep);

// The semi-implicit operators' reference state: copied from the state when the operators are rebuilt (when the run's first or
// last step is not a rebuild step, so the next run, which starts off one, can find it in the checkpoint).
void save_reference_state(Model& model, const lfric::Field& theta, const lfric::Field& rho, const lfric::Field& exner);
// A restart that starts off a rebuild step builds the operators from the checkpointed reference state (the stepper's
// constructor); returns true if it is such a restart (the caller then computes the operators with the reference state).
bool restart_needs_reference_operators(const Model& model);

// A restart (checkpoint_read): the path of the checkpoint file (the step before the first one), and the reads of
// gungho_init_fields' checkpoint branch: the prognostics and then the physics fields over the defaults.
void read_checkpoint_prognostics(Model& model);
void read_checkpoint_physics(Model& model);
// gungho_init_fields: the energy correction's temperature_correction_rate (after energy_correction_initialise zeroes it).
void read_checkpoint_encorr(Model& model);

}  // namespace gungho_model
