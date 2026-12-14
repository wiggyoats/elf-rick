// Initialisation from a start dump (init_option = 'fd_start_dump'): ports of init_fd_prognostics_dump and
// map_fd_to_prognostics (the finite-difference fields UM2LFRic wrote, read as LFRic's XIOS does) and of the physics
// fields the dump fills in place (zh, the cloud fractions, z0msea, the dust).
#pragma once

#include <memory>
#include <string>

#include "apps/gungho_model/atm_fields.hpp"
#include "apps/gungho_model/gungho_model.hpp"

namespace gungho_model {

// A variable of the dump on a function space: a W3 or Wtheta field from a (levels, cells) variable, a 2D field
// from a (cells) one. Every local cell (owned and halo) is filled from the file's global cell order.
lfric::Field read_start_dump_field(const Model& model, const std::string& variable,
                                   const std::shared_ptr<const lfric::FunctionSpace>& fs);

// init_fd_prognostics_dump then map_fd_to_prognostics for u, rho, theta, exner and the mixing ratios.
void start_dump_prognostics(Model& model);

// The same from another file of the same layout (the case's chemistry start file).
lfric::Field read_start_dump_field(const std::string& path, const std::string& variable,
                                   const std::shared_ptr<const lfric::FunctionSpace>& fs);

// StratTrop's chemistry tracers (create_fd_prognostics_mod), read from the file iodef.xml names ('read_chem_start') or else
// the dump, over init_chemistry_fields_alg's values. Part of start_dump_physics_fields.
void start_dump_chemistry_fields(const Model& model, atm::Store& store, const std::string& config_path);

// The dump's physics fields, written into the store as init_fd_prognostics_dump reads them (after the defaults of
// init_physics_prognostics_alg): zh, area/bulk/liquid/frozen fraction, z0msea, and the dust (dust_transform_kernel).
void start_dump_physics_fields(const Model& model, atm::Store& store);

}  // namespace gungho_model
