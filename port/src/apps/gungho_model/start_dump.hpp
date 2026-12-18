// Initialisation from a start dump (init_option = 'fd_start_dump'): ports of init_fd_prognostics_dump and
// map_fd_to_prognostics (the finite-difference fields UM2LFRic wrote, read as LFRic's XIOS does) and of the physics
// fields the dump fills in place (zh, the cloud fractions, z0msea, the dust).
#pragma once

#include <array>
#include <memory>
#include <string>

#include "apps/gungho_model/atm_fields.hpp"
#include "apps/gungho_model/gungho_model.hpp"

namespace gungho_model {

// A field of the dump on a function space (a W3 or Wtheta field, or a 2D one). Through XIOS (as lfric_atm's read_state,
// read_field_generic): the field `id` of the file read_lfric_fd_dump, the owned dofs only, halos dirty. With
// LFRIC_READ_NETCDF, the NetCDF variable `variable` into every local cell (owned and halo).
lfric::Field read_start_dump_field(const Model& model, const std::string& id, const std::string& variable,
                                   const std::shared_ptr<const lfric::FunctionSpace>& fs);

// hydrostatic_balance of map_fd_to_prognostics_alg_mod (shallow atmospheres): with exner_from_rho, the Exner pressure from the
// equation of state at the level eos_height names; then hydrostatic balance with the vertical Coriolis term from there, and, with
// recompute_rho, the density from the equation of state; in the columns of the W3 mask (null: every column).
void hydrostatic_balance(Model& model, const lfric::Field& exner, const lfric::Field& rho, const lfric::Field& theta,
                         const lfric::Field& u, const std::array<lfric::Field, num_moist_factors>& moist_dyn, int eos_height,
                         bool recompute_rho, bool exner_from_rho, const lfric::Field* lbc_mask);

// init_fd_prognostics_dump then map_fd_to_prognostics for u, rho, theta, exner and the mixing ratios.
void start_dump_prognostics(Model& model);

// The same from another file of the same layout (the case's chemistry start file; through XIOS the field id says the file).
lfric::Field read_start_dump_field(const Model& model, const std::string& path, const std::string& id,
                                   const std::string& variable, const std::shared_ptr<const lfric::FunctionSpace>& fs);

// StratTrop's chemistry tracers (create_fd_prognostics_mod), read from the file iodef.xml names ('read_chem_start') or else
// the dump, over init_chemistry_fields_alg's values. Part of start_dump_physics_fields.
void start_dump_chemistry_fields(const Model& model, atm::Store& store, const std::string& config_path);

// The dump's physics fields, written into the store as init_fd_prognostics_dump reads them (after the defaults of
// init_physics_prognostics_alg): zh, area/bulk/liquid/frozen fraction, z0msea, and the dust (dust_transform_kernel).
void start_dump_physics_fields(const Model& model, atm::Store& store);

}  // namespace gungho_model
