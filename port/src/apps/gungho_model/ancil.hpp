// Ancillary files (ancil_option = 'fixed'): reading the netCDF files XIOS reads in lfric_atm, laid out by global
// cell id as the start dump is, with the time axes XIOS gives the time-varying ones. See ancil.cpp.
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "apps/gungho_model/atm_fields.hpp"
#include "apps/gungho_model/gungho_model.hpp"
#include "infrastructure/namelist.hpp"
#include "io/output.hpp"

namespace gungho_model::ancil {

// A variable of an ancillary file: its dimensions (slowest first, the cells last) and values.
struct Variable {
  std::vector<std::size_t> dims;
  std::vector<double> values;
};

// The file a &files key (e.g. "soil_ancil_path") names: <ancil_directory>/<path>.nc
std::string file_path(const Settings& s, const std::string& key);

Variable read_variable(const std::string& path, const std::string& variable);

// gungho_setup_io's ancillary files (UM physics; the static ones on a cold start from a dump, the time-varying ones of
// ancil_option fixed and updating, and the orography of orog_init_option ancil): the files lfric_atm registers for
// reading, in its order, with their XIOS ids and paths (<directory>/<path>, no .nc). The fields are the XML's.
void add_ancil_read_files(const Model& model, const lfric::NamelistFile& nml, std::vector<lfric::io::XiosSetup::ReadFile>& files);

// sync_time_dimensions (time_dimensions_mod), before the context closes: the XIOS time axes whose length is the time
// dimension of the file read (lbc_axis, reynolds_timeseries, emiss_axis, nudging_time_axis), as (axis id, length).
void add_time_dimensions(const Model& model, const lfric::NamelistFile& nml, std::vector<std::pair<std::string, int>>& dims);

// Fills a field of a 2D space from a variable of one value per cell (every local cell, by global id).
lfric::Field read_cells(const Model& model, const std::string& path, const std::string& variable,
                        const std::shared_ptr<const lfric::FunctionSpace>& fs);

// The surface altitude read from the orography ancillary, as init_altitude and setup_orography_alg make it: the W3
// field, and its average to the nodes of W0 (surface_altitude_alg), per cell the (order + 1)^2 horizontal nodes of
// W0 of order 1 (3 x 3, x fastest).
struct SurfaceAltitude {
  lfric::Field w3;
  std::vector<double> w0_nodes;  // [cell * 9 + 3 * jy + jx]
};

// init_altitude (orog_init_option 'ancil'), then surface_altitude_alg and the two min/max log lines.
SurfaceAltitude read_surface_altitude(Model& model);

// assign_orography_field for ancil orography (ancil_orography_spherical_sph): chi_3 from the surface altitude.
void assign_orography(const Settings& s, const lfric::Config& config, const lfric::Coordinates& coords, const SurfaceAltitude& sa);

// ancil_option 'updating': the time axes of the ancillaries stay after the start-up reads and step with the model clock.
// update() is gungho_driver's end of a step: update_variable_fields (a time axis re-reads its window of records when its
// update frequency has passed, shifts the window when the model date reaches the next record, and populates its fields
// when the date reaches its population date) and update_ancils_alg (a new sea ice fraction into the tile fractions, a
// new sea surface temperature into the tile temperatures).
class Updater {
 public:
  struct Impl;
  explicit Updater(std::unique_ptr<Impl> impl);
  ~Updater();
  void update(atm::Store& store, int timestep);

 private:
  std::unique_ptr<Impl> impl_;
};

// The physics fields of ancil_option 'fixed' with a start dump (ancil_fill.cpp): the extra dump reads of
// init_fd_prognostics_dump, the static and time-varying ancillaries (init_variable_fields, read_state), then
// process_inputs_alg (process_land, process_ssi, multi_insert, process_soil, process_snow, set_topography).
// Runs after the store holds the defaults of init_physics_prognostics_alg and the dump's own fields.
// `process_soil` calls the process_soil kernel on the store (its place is between the surface and snow kernels).
// With ancil_option 'updating' it returns the Updater (the time axes), else null.
std::shared_ptr<Updater> init_physics_fields(const Model& model, atm::Store& store, const lfric::NamelistFile& nml,
                                             const std::function<void()>& process_soil);

}  // namespace gungho_model::ancil
