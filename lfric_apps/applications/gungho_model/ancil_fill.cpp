// The physics fields of ancil_option 'fixed' with a start dump: see ancil.hpp.
//
// Order as lfric_atm's gungho_init_fields: init_fd_prognostics_dump's extra reads (soil, tile temperatures, canopy
// water, sea ice, snow), init_variable_fields (the time-varying ancillaries on their yearly interpolating axes),
// read_state (the static ancillaries), then process_inputs_alg's kernels.
#include <netcdf.h>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "applications/gungho_model/ancil.hpp"
#include "applications/gungho_model/coarse_aerosol.hpp"
#include "applications/gungho_model/time_axis.hpp"
#include "infrastructure/log.hpp"
#include "components/lfric-xios/output.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/jules_vegetation_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"

namespace gungho_model::ancil {

using atm::Fld;
using lfric::log_event;
namespace jc = lfric::physics::jules_control_init_mod;

namespace {

// ---------------------------------------------------------------------------------------------------------------
// Dates, time axes and their interpolation: time_axis.hpp

Dur population_frequency(const std::string& f) {
  Dur u;
  if (f == "daily") u.seconds = 86400.0;
  else if (f == "five_days") u.seconds = 5 * 86400.0;
  else if (f == "monthly") u.months = 1;
  else throw std::runtime_error("ancillary: population frequency '" + f + "' is not ported");
  return u;
}



// ---------------------------------------------------------------------------------------------------------------
// Fields of the store

bool usable(atm::Store& store, const std::string& name) {
  if (!store.has(name)) return false;
  const Fld& f = store[name];
  return !f.empty && f.fs;
}

// the index of value k (a level of a 3D field, a data value of a 2D multidata field) of cell c
std::size_t index_of(const Fld& f, const int cell, const int k) {
  const std::size_t base = static_cast<std::size_t>(f.fs->dofmap_host(cell, 0));
  return f.nlay == 1 ? base * static_cast<std::size_t>(f.ndata) + static_cast<std::size_t>(k) : base + static_cast<std::size_t>(k);
}

// the number of values per cell the field takes from a file variable: levels of a 3D field, values per dof of a 2D one
int nvalues(const Fld& f) {
  if (f.nlay == 1) return f.ndata;
  if (f.ndata != 1) throw std::runtime_error("ancillary: the 3D field " + f.name + " has several values per dof");
  return f.fs->kind() == lfric::FsKind::Wtheta ? f.nlay + 1 : f.nlay;
}

// The owned values of a field of the store from the XIOS field `id` (read_field_generic: nvalues per column, integers
// truncated); halo columns are left as they are, as the Fortran leaves them dirty.
void fill_xios(Fld& f, lfric::io::Output& out, const std::string& id, const int nowned) {
  const int nk = nvalues(f);
  std::vector<double> v(static_cast<std::size_t>(nowned) * static_cast<std::size_t>(nk));
  out.read_columns(id, v.data(), nk, nowned);
  for (int c = 0; c < nowned; ++c)
    for (int k = 0; k < nk; ++k) {
      const std::size_t i = index_of(f, c, k);
      const double x = v[static_cast<std::size_t>(c) * static_cast<std::size_t>(nk) + static_cast<std::size_t>(k)];
      if (f.is_int) f.i[i] = static_cast<std::int32_t>(x);
      else f.r[i] = x;
    }
}

// the index of the first value of cell c of a field of one dof per cell (ndata values)
std::size_t cell_base(const Fld& f, const int c) {
  return static_cast<std::size_t>(f.fs->dofmap_host(c, 0)) * static_cast<std::size_t>(f.ndata);
}

// multi_insert_kernel: ndata values of `in` into `out` from (one-based) start_ind, in each owned cell
void multi_insert_cells(Fld& out, const Fld& in, const int nowned, const int start_ind, const int ndata) {
  for (int c = 0; c < nowned; ++c)
    for (int i = 0; i < ndata; ++i) {
      const std::size_t o = cell_base(out, c) + static_cast<std::size_t>(i + start_ind - 1), n = cell_base(in, c) + static_cast<std::size_t>(i);
      if (out.is_int) out.i[o] = static_cast<std::int32_t>(in.r[n]);
      else out.r[o] = in.r[n];
    }
}

// process_ssi_kernel (with the sea ice not coupled): the sea ice tiles' fractions from the ancillary's, and the sea tile the rest; with
// amip_ice_thick (sea_ice_thickness given) also the ice's thickness, 2 m in the northern hemisphere and 1 m in the southern, by its cover
void process_ssi(Fld& tile_fraction, const Fld& sea_ice_fraction, Fld* sea_ice_thickness, const Fld& latitude, const int nowned) {
  const int n_land = jc::n_land_tile, first_sea = jc::first_sea_tile, first_sea_ice = jc::first_sea_ice_tile,
            n_sea_ice = jc::n_sea_ice_tile;
  const double min_sea_ice_frac = 0.1;  // (l_couple_sea_ice is false)
  for (int c = 0; c < nowned; ++c) {
    const std::size_t tf = cell_base(tile_fraction, c), si = cell_base(sea_ice_fraction, c);
    double tot_ice = 0.0;
    for (int i = first_sea_ice; i <= first_sea_ice + n_sea_ice - 1; ++i) tot_ice = tot_ice + tile_fraction.r[tf + static_cast<std::size_t>(i - 1)];
    double sum_land = 0.0;
    for (int i = 0; i < n_land; ++i) sum_land = sum_land + tile_fraction.r[tf + static_cast<std::size_t>(i)];
    double tot_land = std::min(sum_land, 1.0);
    double tot_land_r_um = std::min(sum_land, 1.0);
    const double sea_frac = tile_fraction.r[tf + static_cast<std::size_t>(first_sea - 1)];
    if (tot_land < 1.0 && sea_frac == 0.0 && tot_ice == 0.0) tot_land = 1.0;
    if (tot_land_r_um < 1.0 && sea_frac == 0.0 && tot_ice == 0.0) tot_land_r_um = 1.0;
    tot_ice = 0.0;
    int i_sice = 0;
    for (int i = first_sea_ice; i <= first_sea_ice + n_sea_ice - 1; ++i) {
      ++i_sice;
      if (sea_ice_fraction.r[si + static_cast<std::size_t>(i_sice - 1)] > min_sea_ice_frac && tot_land_r_um < 1.0)
        tile_fraction.r[tf + static_cast<std::size_t>(i - 1)] = sea_ice_fraction.r[si + static_cast<std::size_t>(i_sice - 1)] * (1.0 - tot_land_r_um);
      else
        tile_fraction.r[tf + static_cast<std::size_t>(i - 1)] = 0.0;
      tot_ice = tot_ice + tile_fraction.r[tf + static_cast<std::size_t>(i - 1)];
    }
    tile_fraction.r[tf + static_cast<std::size_t>(first_sea - 1)] = std::max(1.0 - tot_land - tot_ice, 0.0);
    if (sea_ice_thickness) {
      const double ice_thick = latitude.r[cell_base(latitude, c)] > 0.0 ? 2.0 : 1.0;
      const std::size_t st = cell_base(*sea_ice_thickness, c);
      for (int i = 0; i < n_sea_ice; ++i)
        sea_ice_thickness->r[st + static_cast<std::size_t>(i)] = tot_land < 1.0 ? ice_thick * tot_ice / (1.0 - tot_land) : 0.0;
    }
  }
}

// read_field_time_var: each field's <field>_data, the whole of the file's series for the owned cells (domain face,
// the vertical axis of the field's space on a 3D mesh, the time axis, the ndata axis; slowest last), -huge to RMDI,
// and the records of the window (index_data(1:window_size)) kept for populate_axis. A field read on the aerosol mesh has that mesh's
// domain, <mesh name>_face.
void receive_window(atm::Store& store, Axis& a, lfric::io::Output& out, const CoarseAerosol* aerosol) {
  const int ntime = static_cast<int>(a.time_data.size());
  for (AxisField& af : a.fields) {
    const std::string domain = af.aerosol_mesh ? aerosol->mesh_name() + "_face" : std::string("face");
    const int mesh_cells = af.aerosol_mesh ? aerosol->store.nowned : store.nowned;
    const int ni = out.domain_ni(domain);
    if (ni != mesh_cells) throw std::runtime_error("ancillary: the XIOS domain " + domain + " has " + std::to_string(ni) + " cells, the mesh owns " + std::to_string(mesh_cells));
    const Fld& f = store[af.field];
    const lfric::FsKind kind = f.fs->kind();
    if (kind != lfric::FsKind::W3 && kind != lfric::FsKind::Wtheta)
      throw std::runtime_error("Time varying fields only readable for W3, WTheta or W2H function spaces");
    const int vert_levels = f.nlay == 1 ? 1 : out.axis_n_glo(kind == lfric::FsKind::W3 ? "vert_axis_half_levels" : "vert_axis_full_levels");
    const int ndata = f.ndata;
    if (ndata != 1 && vert_levels != 1 && !af.ndata_first)
      throw std::runtime_error("Only ndata_first ordering supported for read_field_time_var: " + af.field);
    std::vector<double> data = out.recv(af.field + "_data", ni * vert_levels * ntime * ndata);
    for (double& x : data)
      if (x == -DBL_MAX) x = lfric::RMDI;
    const int window = static_cast<int>(a.window.size());
    af.ncells = ni;
    af.nk = vert_levels * ndata;
    af.window_values.assign(static_cast<std::size_t>(window) * ni * af.nk, 0.0);
    for (int i = 0; i < ndata; ++i)
      for (int j = 0; j < window; ++j) {
        const int t = a.window[static_cast<std::size_t>(j)];
        for (int k = 0; k < vert_levels; ++k)
          for (int c = 0; c < ni; ++c) {
            const int kk = vert_levels == 1 ? i : (ndata == 1 ? k : k * ndata + i);
            af.window_values[(static_cast<std::size_t>(j) * ni + c) * af.nk + kk] =
                data[((static_cast<std::size_t>(i) * ntime + t) * vert_levels + k) * ni + c];
          }
      }
  }
}

// populate_model_fields: each field of the axis from the interpolation of its two records at the model date (through
// XIOS, of the owned cells, from the window read). When the data and the model field are on different meshes (the aerosol mesh and the
// prime mesh) the interpolated values are mapped by map_scalar_intermesh, with lowest_order its lowest_order_flag.
void populate_axis(atm::Store& store, const Axis& a, const Date& date, const Date& time_origin, const bool log, CoarseAerosol* aerosol,
                   const bool lowest_order) {
  const Window w = a.interpolating ? window_of(a, date, time_origin) : Window{};
  for (const AxisField& f : a.fields) {
    if (log) log_event("Updating " + f.field);
    const bool model_on_aerosol_mesh = aerosol && aerosol->holds(f.field);
    Fld& model_field = model_on_aerosol_mesh ? aerosol->store[f.field] : store[f.field];
    const bool regrid = model_on_aerosol_mesh != f.aerosol_mesh;
    Fld data;  // interpolating_field, on the data's mesh
    if (regrid) {
      if (model_field.fs->kind() != lfric::FsKind::Wtheta || model_field.nlay == 1 || model_field.ndata != 1)
        throw std::runtime_error("ancillary: mapping " + f.field + " between meshes is ported for single-valued Wtheta fields only");
      if (f.aerosol_mesh) {
        data = aerosol->wtheta_field(f.field);
      } else {
        data = store[f.field];
      }
    }
    Fld& fld = regrid ? data : model_field;
    const std::size_t s1 = static_cast<std::size_t>(a.current_window - 1), s2 = static_cast<std::size_t>(a.current_window);
    for (int c = 0; c < f.ncells; ++c)
      for (int k = 0; k < f.nk; ++k) {
        const std::size_t i = f.ndata_first ? static_cast<std::size_t>(fld.fs->dofmap_host(c, 0)) * fld.ndata + k : index_of(fld, c, k);
        if (!a.interpolating) {
          fld.r[i] = f.window_values[static_cast<std::size_t>(c) * f.nk + k];
          continue;
        }
        const double v1 = f.window_values[(s1 * f.ncells + c) * f.nk + k], v2 = f.window_values[(s2 * f.ncells + c) * f.nk + k];
        fld.r[i] = interpolate(w, v1, v2);
      }
    if (regrid && f.aerosol_mesh) aerosol->to_fine(model_field, data, lowest_order);
    else if (regrid) aerosol->to_coarse(model_field, data);
  }
}

// update_fields: the window's records (read_window), through XIOS received here
void update_window(atm::Store& store, Axis& a, lfric::io::Output* out, const CoarseAerosol* aerosol) {
  read_window(a);
  receive_window(store, a, *out, aerosol);
}

}  // namespace

// The state of ancil_option 'updating': the time axes (init_ancils' ancil_times_list) and the clock they follow
struct Updater::Impl {
  std::vector<Axis> axes;
  std::vector<std::string> axis_file;
  Date start, origin;
  double dt = 0.0;
  int nowned = 0;
  bool surface_jules = true, amip_ice_thick = false;
  lfric::io::Output* output = nullptr;  // (through XIOS: the model's)
  CoarseAerosol* aerosol = nullptr;     // the aerosol mesh, or null
  bool lowest_order = false;            // lowest_order_aero_flag (gungho_driver's regrid_lowest_order, used by the updates only)
};

Updater::Updater(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
Updater::~Updater() = default;

// gungho_driver's end of step: update_variable_fields (each axis steps, and populates its fields when its population
// date is reached), then update_ancils_alg (the sea ice and sea surface temperature into the tiles)
void Updater::update(atm::Store& store, const int timestep) {
  Impl& m = *impl_;
  // the XIOS date: the start date plus the steps taken
  const Date model_date = date_from_seconds(m.start.seconds() + static_cast<double>(timestep) * m.dt);
  const double now = model_date.seconds();
  for (Axis& a : m.axes) {
    // step
    while (!(now <= a.next_population.seconds())) a.next_population = add(a.next_population, a.population);
    if (a.next_update.seconds() <= now) {
      update_window(store, a, m.output, m.aerosol);
      a.next_update = add(model_date, a.update);
    }
    if (!(a.time_data[0].seconds() <= now && now < a.time_data[1].seconds())) shift_forward(a);
    // populate_fields
    a.populate_now = a.next_population.seconds() <= now;
    if (a.populate_now) populate_axis(store, a, model_date, m.origin, true, m.aerosol, m.lowest_order);
  }
  if (!m.surface_jules) return;
  for (const Axis& a : m.axes) {
    if (!a.populate_now) continue;
    if (a.name == "sea_ice_time") process_ssi(store["tile_fraction"], store["sea_ice_fraction"], m.amip_ice_thick ? &store["sea_ice_thickness"] : nullptr,
                                               store["latitude"], m.nowned);
    else if (a.name == "sst_time")
      multi_insert_cells(store["tile_temperature"], store["tstar_sea"], m.nowned, jc::first_sea_tile, jc::n_sea_tile);
  }
}

std::shared_ptr<Updater> init_physics_fields(const Model& model, atm::Store& store, const lfric::NamelistFile& nml,
                                             const std::function<void()>& process_soil, CoarseAerosol* const aerosol_mesh) {
  const Settings& s = model.settings;
  using lfric::physics::jules_snow_mod::nsmax;

  // The configuration this port covers (the Fortran's other branches are not ported)
  if (nml.get_logical("jules_surface", "l_urban2t", false)) throw std::runtime_error("ancillaries: l_urban2t is not ported");
  // The sources 'surf' are analyses: files of one record (or a series), taken without interpolation. The Fortran's snow analysis
  // needs a checkpoint dump (UPSTREAM_ISSUES N31), and stepping an axis of one record reads past it (N32).
  const bool from_checkpoint = s.checkpoint_dump.on;
  const std::string snow_source = nml.get_string("initialization", "snow_source", "start_dump");
  const std::string sst_source = nml.get_string("initialization", "sst_source", "ancillary");
  const std::string sea_ice_source = nml.get_string("initialization", "sea_ice_source", "ancillary");
  const bool snow_surf = snow_source == "surf";
  if (snow_source != "start_dump" && !(snow_surf && from_checkpoint))
    throw std::runtime_error("ancillaries: snow_source '" + snow_source + "' is not ported with this start");
  if (sst_source != "ancillary" && sst_source != "surf" && sst_source != "start_dump")
    throw std::runtime_error("ancillaries: sst_source '" + sst_source + "' is not ported");
  // create_fd_prognostics makes the dump's sea ice only when the sea ice is coupled (a build with OASIS, and NEMO and SI3 beside it), which
  // the port does not have. Without the coupling the Fortran stops too: process_inputs_alg finds no sea_ice_fraction.
  if (sea_ice_source != "ancillary" && sea_ice_source != "surf")
    throw std::runtime_error("ancillaries: sea_ice_source '" + sea_ice_source + "' needs the coupling to a sea ice model, which is not ported");
  // the dump's sea surface temperature: read with the other fields of the dump, once. (The Fortran's update_ancils_alg wants the ancillary's
  // with 'updating', and a checkpoint dump has none: it stops.)
  const bool sst_from_dump = sst_source == "start_dump";
  if (sst_from_dump && s.ancil.updating) throw std::runtime_error("ancillaries: sst_source 'start_dump' with ancil_option 'updating': the Fortran stops too");
  if (sst_from_dump && from_checkpoint) throw std::runtime_error("ancillaries: sst_source 'start_dump' with a checkpoint dump: the Fortran stops too");
  if (s.ancil.updating && (snow_surf || sst_source == "surf" || sea_ice_source == "surf"))
    throw std::runtime_error("ancillaries: the sources 'surf' with ancil_option 'updating' are not ported");
  if (nml.get_logical("initialization", "coarse_orography_ancil", false)) throw std::runtime_error("ancillaries: coarse_orography_ancil is not ported");
  if (s.aerosol_mesh.ancil && !aerosol_mesh) throw std::runtime_error("ancillaries: coarse ancillaries without the aerosol mesh");
  const std::string glomap = nml.get_string("aerosol", "glomap_mode", "off");
  if (glomap != "dust_and_clim" && glomap != "climatology" && glomap != "off" && glomap != "ukca")
    throw std::runtime_error("ancillaries: glomap_mode '" + glomap + "' is not ported");
  const std::string chem_scheme = nml.get_string("chemistry", "chem_scheme", "none");
  // (the UKCA emission ancillaries of glomap_mode ukca on the updating path, and StratTrop's)
  const bool ukca_emissions = glomap == "ukca" && s.ancil.updating;
  const std::string emissions_set = nml.get_string("aerosol", "emissions", "GC3");
  if (ukca_emissions && emissions_set != "GC5" && emissions_set != "GC3")
    throw std::runtime_error("ancillaries: aerosol emissions other than GC3 and GC5 are not ported");
  const bool gc3 = ukca_emissions && emissions_set == "GC3";
  const std::string topography = nml.get_string("radiation", "topography", "flat");
  const bool horizon = topography == "horizon";
  const int n_horiz_ang = horizon ? nml.get_int("radiation", "n_horiz_ang") : 0;
  const int n_horiz_layer = horizon ? nml.get_int("radiation", "n_horiz_layer") : 0;
  if (horizon && n_horiz_layer != 1) throw std::runtime_error("ancillaries: topography 'horizon' with n_horiz_layer other than 1 is not ported");
  const bool amip_ice_thick = nml.get_logical("jules_sea_seaice", "amip_ice_thick", false);

  const int n_land = jc::n_land_tile, first_sea = jc::first_sea_tile, first_sea_ice = jc::first_sea_ice_tile,
            n_sea_ice = jc::n_sea_ice_tile, n_sea = jc::n_sea_tile;
  const int snow_lev_tile = n_land * nsmax;

  std::vector<std::string> locals;  // fields made here only (the Fortran's `_in` and ancillary-only fields)
  const auto local = [&](const std::string& name, const int ndata) -> Fld& {
    locals.push_back(name);
    Fld& f = store.create_2d(name, ndata);
    std::fill(f.r.begin(), f.r.end(), 0.0);
    return f;
  };
  // a field that is in the store (and not empty), or null
  const auto has = [&](const std::string& name) { return usable(store, name); };

  // A restart (checkpoint_read): gungho_init_fields reads no dump variable or static ancillary and does not run process_inputs_alg
  // (the checkpoint holds the fields); with ancil_option 'updating' it still sets the time axes up and does not populate the time-varying
  // fields (init_variable_fields populates only at the clock's initialisation: the checkpoint's values stay until the first update).
  const bool restart = model.config.io.checkpoint_read;
  // (the fields of a start dump and the static ancillaries: init_option fd_start_dump only. A checkpoint dump holds them all)
  const bool cold_start = s.start_dump.on && !restart;
  // ----- 1. init_fd_prognostics_dump: the dump's extra variables ------------------------------------------------
  if (cold_start) {
    const struct { const char* var; const char* field; } in_place[] = {
        {"dd_mf_cb", "dd_mf_cb"}, {"soil_sat_frac", "soil_sat_frac"}, {"water_table", "water_table"},
        {"wetness_under_soil", "wetness_under_soil"}, {"soil_temperature", "soil_temperature"},
        {"soil_moisture", "soil_moisture"}, {"surface_conductance", "surface_conductance"}, {"snow_soot", "snow_soot"},
        {"sea_ice_temperature", "sea_ice_temperature"},
        {"tile_snow_layer_thickness", "snow_layer_thickness"}, {"tile_snow_layer_ice_mass", "snow_layer_ice_mass"},
        {"tile_snow_layer_liq_mass", "snow_layer_liq_mass"}, {"tile_snow_layer_temp", "snow_layer_temp"},
        {"tile_snow_layer_rgrain", "snow_layer_rgrain"}};
    // (through XIOS: the field read_<field> of read_lfric_fd_dump)
    const auto from_dump = [&](Fld& f, const char* /*var*/) {
      const std::string id = std::string("read_") + f.name;
      fill_xios(f, *model.output, id, store.nowned);
    };
    for (const auto& e : in_place)
      if (has(e.field)) from_dump(store[e.field], e.var);
    // the fields only process_inputs reads
    const struct { const char* var; const char* field; int ndata; } extra[] = {
        {"tile_canopy_water", "can_water_in", 0}, {"tile_temperature", "land_tile_temp", 0},
        {"tstar_sea_ice", "tstar_sea_ice", 1}, {"tile_snow_mass", "tile_snow_mass_in", 0},
        {"tile_n_snow_layers", "n_snow_layers_in", 0}, {"tile_snow_depth", "snow_depth_in", 0},
        {"tile_snow_rgrain", "tile_snow_rgrain_in", 0}, {"tile_snow_under_canopy", "snow_under_canopy_in", 0},
        {"tile_snowpack_density", "snowpack_density_in", 0}};
    for (const auto& e : extra) from_dump(local(e.field, e.ndata ? e.ndata : n_land), e.var);
    if (sst_from_dump) from_dump(local("tstar_sea", 1), "tstar");
  }

  // ----- 2. read_state: the static ancillaries --------------------------------------------------------------------
  const auto path = [&](const char* key) { return file_path(s, key); };
  // (through XIOS: the field of the XML's file definition whose id is the field's name, read_field_generic)
  const auto read_static = [&](Fld& f, const char* /*key*/, const char* /*variable*/) {
    fill_xios(f, *model.output, f.name, store.nowned);
  };
  const auto static_field = [&](const char* field, const char* key, const char* variable) {
    if (!cold_start || !has(field)) return;
    read_static(store[field], key, variable);
  };
  const auto static_local = [&](const char* field, const int ndata, const char* key, const char* variable) -> Fld& {
    Fld& f = local(field, ndata);
    if (cold_start) read_static(f, key, variable);
    return f;
  };
  Fld& land_area_fraction = static_local("land_area_fraction", 1, "land_area_ancil_path", "land_area_fraction");
  Fld& land_tile_fraction = static_local("land_tile_fraction", n_land, "surface_frac_ancil_path", "vegetation_area_fraction");
  static_field("soil_albedo", "soil_ancil_path", "soil_albedo");
  if (nml.get_logical("jules_surface", "l_vary_z0m_soil", false))
    static_field("soil_roughness", "soil_rough_ancil_path", "surface_roughness_length");
  static_field("soil_thermal_cond", "soil_ancil_path", "soil_thermal_conductivity");
  static_field("soil_moist_wilt", "soil_ancil_path", "volume_fraction_of_condensed_water_in_soil_at_wilting_point");
  static_field("soil_moist_crit", "soil_ancil_path", "volume_fraction_of_condensed_water_in_soil_at_critical_point");
  static_field("soil_moist_sat", "soil_ancil_path", "soil_porosity");
  static_field("soil_cond_sat", "soil_ancil_path", "soil_hydraulic_conductivity_at_saturation");
  static_field("soil_thermal_cap", "soil_ancil_path", "soil_thermal_capacity");
  static_field("soil_suction_sat", "soil_ancil_path", "soil_suction_at_saturation");
  static_field("clapp_horn_b", "soil_ancil_path", "m01s00i207");
  static_field("mean_topog_index", "hydtop_ancil_path", "topidx");
  static_field("stdev_topog_index", "hydtop_ancil_path", "standard_deviation_topographic_index");
  static_field("sd_orog", "orography_subgrid_ancil_path", "m01s00i034");
  static_field("grad_xx_orog", "orography_subgrid_ancil_path", "m01s00i035");
  static_field("grad_xy_orog", "orography_subgrid_ancil_path", "m01s00i036");
  static_field("grad_yy_orog", "orography_subgrid_ancil_path", "m01s00i037");
  static_field("peak_to_trough_orog", "orography_subgrid_ancil_path", "m01s00i018");
  static_field("silhouette_area_orog", "orography_subgrid_ancil_path", "m01s00i017");
  Fld* grad_x_orog = nullptr;
  Fld* grad_y_orog = nullptr;
  if (topography == "slope" || horizon) {
    grad_x_orog = &static_local("grad_x_orog", 1, "orography_subgrid_ancil_path", "m01s00i005");
    grad_y_orog = &static_local("grad_y_orog", 1, "orography_subgrid_ancil_path", "m01s00i006");
  }
  // (the horizon angles and their directions: n_horiz_ang * n_horiz_layer and n_horiz_ang values per cell)
  if (horizon) {
    static_field("horizon_angle", "orography_subgrid_ancil_path", "horizon_angle");
    static_field("horizon_aspect", "orography_subgrid_ancil_path", "horizon_aspect");
  }
  // (init_ancils: EMISSION ANCILS (dust only), glomap dust_and_clim or ukca with a start dump)
  if (glomap == "dust_and_clim" || glomap == "ukca") {
    static_field("soil_clay", "soil_dust_ancil_path", "volume_fraction_of_clay_in_soil");
    static_field("soil_sand", "soil_dust_ancil_path", "volume_fraction_of_sand_in_soil");
    static_field("dust_mrel", "soil_dust_ancil_path", "mass_fraction_of_dust_in_size_bins");
  }

  // the natural SO2 emission (a 3D record): create_fd_ancils with glomap_mode ukca and ancil_option updating, from a start dump
  if (ukca_emissions) static_field("emiss_so2_nat", "emiss_so2_nat_ancil_path", "emissions_SO2_nat_kgSO2");

  // ----- 3. init_variable_fields: the time-varying ancillaries at the model start date ------------------------------
  // The time axes in the order of init_ancils (the order the Fortran's list holds them): each is set up, aligned, read and
  // its fields populated. With ancil_option 'updating' the axes stay and step at the end of every model step.
  const Date start_date = parse_date(nml.get_string("time", "calendar_start"));
  // (a restart sets the axes up at the clock's date, timestep_start - 1 steps after the calendar start)
  const Date model_date = restart ? date_from_seconds(start_date.seconds() + static_cast<double>(model.timestep) * s.dt) : start_date;
  const Date time_origin = parse_date(nml.get_string("time", "calendar_origin"));
  const bool updating = s.ancil.updating;
  if (!sst_from_dump) local("tstar_sea", 1);
  Fld& tstar_sea = store["tstar_sea"];
  Fld& sea_ice_fraction = local("sea_ice_fraction", n_sea_ice);
  std::vector<Axis> axes;
  std::vector<std::string> axis_file;  // the file definition (XIOS id) of each axis: its output_freq is the update frequency
  const auto add_axis = [&](const char* name, const char* file_id, const char* key, const char* pop, std::vector<AxisField> fields,
                            bool yearly = true, bool analysis = false) {
    Axis a;
    a.name = name;
    a.yearly = yearly;
    if (analysis) {  // (window_size=1, interp_flag=.false.)
      a.window_size = 1;
      a.interpolating = false;
    }
    a.path = path(key);
    a.population = population_frequency(pop);
    a.fields = std::move(fields);
    axes.push_back(std::move(a));
    axis_file.push_back(file_id);
  };
  add_axis("plant_func_time", "plant_func_ancil", "plant_func_ancil_path", "daily",
           [&] {
             std::vector<AxisField> f;
             for (const char* name : {"canopy_height", "leaf_area_index"})
               if (has(name)) f.push_back({name, name, true});
             return f;
           }());
  if (nml.get_logical("jules_radiation", "l_sea_alb_var_chl", false) && has("chloro_sea"))
    add_axis("sea_time", "sea_ancil", "sea_ancil_path", "daily", {{"chloro_sea", "mass_concentration_of_chlorophyll_a_in_sea_water", false}});
  // (time_axis_type's initialise: an axis is yearly when its time field is on the monthly_climatology axis. The files of these two
  // differ between configurations: a climatology, a series of real dates (reynolds_timeseries) or an analysis (one_time_axis))
  const auto climatology = [&](const char* time_field) { return model.output->field_axis_ref(time_field) == "monthly_climatology"; };
  if (!sst_from_dump)
    add_axis("sst_time", "sst_ancil", "sst_ancil_path", "daily", {{"tstar_sea", "surface_temperature", false}}, climatology("sst_time"),
             sst_source == "surf");
  {
    std::vector<AxisField> f;
    if (!amip_ice_thick && has("sea_ice_thickness")) f.push_back({"sea_ice_thickness", "sea_ice_thickness", false});
    f.push_back({"sea_ice_fraction", "sea_ice_area_fraction", false});
    add_axis("sea_ice_time", "sea_ice_ancil", "sea_ice_ancil_path", "daily", std::move(f), climatology("sea_ice_time"),
             sea_ice_source == "surf");
  }
  // the snow analysis: the tiles' snow (process_inputs puts it in) and the layers' fields themselves
  if (snow_surf) {
    std::vector<AxisField> f;
    for (const char* name : {"tile_snow_rgrain_in", "tile_snow_mass_in", "snow_under_canopy_in", "snow_depth_in", "snowpack_density_in",
                             "n_snow_layers_in"}) {
      local(name, n_land);
      f.push_back({name, name, false});
    }
    for (const char* name : {"snow_layer_thickness", "snow_layer_ice_mass", "snow_layer_liq_mass", "snow_layer_temp", "snow_layer_rgrain"})
      f.push_back({name, name, false});
    add_axis("snow_time", "snow_analysis_ancil", "snow_analysis_ancil_path", "daily", std::move(f), false, true);
  }
  // the observed snow-free surface albedos (visible, near infrared)
  if (nml.get_logical("jules_radiation", "l_albedo_obs", false)) {
    add_axis("albedo_vis_time", "albedo_vis_ancil", "albedo_vis_ancil_path", "daily",
             {{"albedo_obs_vis", "surface_diffuse_albedo_of_photosynthetically_active_radiation_assuming_no_snow", false}});
    add_axis("albedo_nir_time", "albedo_nir_ancil", "albedo_nir_ancil_path", "daily",
             {{"albedo_obs_nir", "surface_diffuse_albedo_of_near_infra_red_radiation_assuming_no_snow", false}});
  }
  if (has("ozone")) add_axis("ozone_time", "ozone_ancil", "ozone_ancil_path", "monthly", {{"ozone", "mass_fraction_of_ozone_in_air", false}});
  // the murk emission (init_ancils, right after the ozone: murk_prognostic; a monthly climatology, interpolated)
  if (has("murk_source")) add_axis("murk_time", "emiss_murk_ancil", "emiss_murk_ancil_path", "monthly", {{"murk_source", "m01s00i057", false}});
  if (glomap == "dust_and_clim" || glomap == "climatology") {
    static const std::pair<const char*, const char*> aerosols[] = {
        {"n_ait_sol", "AiSo___103"}, {"ait_sol_su", "AiSoSU_104"}, {"ait_sol_bc", "AiSoBC_105"}, {"ait_sol_om", "AiSoOC_106"},
        {"n_acc_sol", "AcSo___107"}, {"acc_sol_su", "AcSoSU_108"}, {"acc_sol_bc", "AcSoBC_109"}, {"acc_sol_om", "AcSoOC_110"},
        {"acc_sol_ss", "AcSoSS_111"}, {"n_cor_sol", "CoSo___113"}, {"cor_sol_su", "CoSoSU_114"}, {"cor_sol_bc", "CoSoBC_115"},
        {"cor_sol_om", "CoSoOC_116"}, {"cor_sol_ss", "CoSoSS_117"}, {"n_ait_ins", "AiIn___119"}, {"ait_ins_bc", "AiInBC_120"},
        {"ait_ins_om", "AiInOC_121"}};
    std::vector<AxisField> f;
    for (const auto& a : aerosols)
      if (has(a.first)) f.push_back({a.first, a.second, false});
    add_axis("aerosols_time", "aerosols_ancil", "aerosols_ancil_path", "daily", std::move(f));
  }
  // The UKCA emissions (create_fd_ancils, in its order): glomap_mode ukca with ancil_option updating. The axes with
  // axis_ref monthly_climatology are yearly; those of emiss_axis (the BC, OC and SO2 series) are time series of real dates.
  const auto emission_axis = [&](const char* name, const char* file_id, const char* field, const char* variable, const bool yearly) {
    if (!has(field)) throw std::runtime_error(std::string("ancillaries: the emission field ") + field + " is not allocated");
    const std::string key = std::string(file_id) + "_path";
    add_axis(name, file_id, key.c_str(), "daily", {{field, variable, false}}, yearly);
  };
  if (ukca_emissions) {
    emission_axis("em_bc_bf_time", "emiss_bc_biofuel_ancil", "emiss_bc_biofuel", "emissions_BC_biofuel", false);
    emission_axis("em_bc_ff_time", "emiss_bc_fossil_ancil", "emiss_bc_fossil", "emissions_BC_fossil", false);
    emission_axis("em_dms_lnd_time", "emiss_dms_land_ancil", "emiss_dms_land", "emissions_DMS", true);
    emission_axis("dms_ocn_time", "dms_conc_ocean_ancil", "dms_conc_ocean", "mole_concentration_of_dimethyl_sulfide_in_sea_water", true);
    emission_axis("em_mterp_time", "emiss_monoterp_ancil", "emiss_monoterp", "emissions_Monoterp", true);
    emission_axis("em_om_bf_time", "emiss_om_biofuel_ancil", "emiss_om_biofuel", "emissions_OC_biofuel", false);
    emission_axis("em_om_ff_time", "emiss_om_fossil_ancil", "emiss_om_fossil", "emissions_OC_fossil", false);
    emission_axis("em_so2_lo_time", "emiss_so2_low_ancil", "emiss_so2_low", "emissions_SO2_all_low_kgSO2", false);
    if (gc3) {
      // emissions == GC3: the high-level SO2 here, the 3D biomass burning after the natural SO2 (see below)
      emission_axis("em_so2_hi_time", "emiss_so2_high_ancil", "emiss_so2_high", "emissions_SO2_high", true);
    } else {
      // emissions == GC5
      emission_axis("em_bc_bb_hi_time", "emiss_bc_biomass_hi_ancil", "emiss_bc_biomass_high", "emissions_BC_biomass_high", false);
      emission_axis("em_bc_bb_lo_time", "emiss_bc_biomass_lo_ancil", "emiss_bc_biomass_low", "emissions_BC_biomass_low", false);
      emission_axis("em_om_bb_hi_time", "emiss_om_biomass_hi_ancil", "emiss_om_biomass_high", "emissions_OC_biomass_high", false);
      emission_axis("em_om_bb_lo_time", "emiss_om_biomass_lo_ancil", "emiss_om_biomass_low", "emissions_OC_biomass_low", false);
    }
    // (a start dump: the natural SO2, one 3D record, read once with the static ancillaries below)
    if (gc3) {
      emission_axis("em_bc_bb_time", "emiss_bc_biomass_ancil", "emiss_bc_biomass", "emissions_BC_biomass", true);
      emission_axis("em_om_bb_time", "emiss_om_biomass_ancil", "emiss_om_biomass", "emissions_OC_biomass", true);
    }
  }
  // The offline oxidants (GLOMAP-mode UKCA with ancil_option updating and chem_scheme offline_ox): five monthly climatologies
  if (ukca_emissions && chem_scheme == "offline_ox") {
    static const char* const ox[][3] = {{"h2o2_limit", "H2O2", "h2o2_limit"}, {"ho2", "HO2", "ho2"}, {"no3", "NO3", "no3"},
                                        {"o3", "O3", "o3"}, {"oh", "OH", "oh"}};
    for (const auto& o : ox) {
      if (!has(o[0])) throw std::runtime_error(std::string("ancillaries: the oxidant field ") + o[0] + " is not allocated");
      const std::string id = std::string(o[2]) + "_ancil", key = id + "_path", name = std::string(o[2]) + "_time";
      add_axis(name.c_str(), id.c_str(), key.c_str(), "daily", {{o[0], o[1], false}});
    }
  }
  // EasyAerosol (easyaerosol_cdnc with ancil_option updating): the cloud droplet number concentration, a five-daily monthly climatology
  if (updating && nml.get_logical("aerosol", "easyaerosol_cdnc", false)) {
    if (!has("cloud_drop_no_conc")) throw std::runtime_error("ancillaries: cloud_drop_no_conc is not allocated");
    add_axis("cloud_drop_no_conc_time", "cloud_drop_no_conc_ancil", "cloud_drop_no_conc_ancil_path", "five_days",
             {{"cloud_drop_no_conc", "cloud_drop_no_conc", false}});
  }
  // EasyAerosol (easyaerosol_sw and _lw with ancil_option updating): the band-resolved climatologies, five-daily
  for (const char* sw_lw : {"sw", "lw"}) {
    if (!(updating && nml.get_logical("aerosol", (std::string("easyaerosol_") + sw_lw).c_str(), false))) continue;
    for (const char* q : {"asymmetry", "absorption", "extinction"}) {
      const std::string field = std::string("easy_") + q + "_" + sw_lw, id = field + "_ancil", key = id + "_path";
      if (!has(field.c_str())) throw std::runtime_error("ancillaries: the easy aerosol field " + field + " is not allocated");
      AxisField af{field, field, false};
      af.ndata_first = true;
      add_axis((field + "_time").c_str(), id.c_str(), key.c_str(), "five_days", {af});
    }
  }
  // StratTrop (chem_scheme strattrop or strat_test with ancil_option updating): the 12 emissions, all monthly climatologies
  if (s.ancil.updating && (chem_scheme == "strattrop" || chem_scheme == "strat_test")) {
    static const char* const em[][3] = {
        {"c2h6", "emissions_C2H6", ""}, {"c3h8", "emissions_C3H8", ""}, {"c5h8", "emissions_C5H8", ""},
        {"ch4", "emissions_CH4", ""}, {"co", "emissions_CO", ""}, {"hcho", "emissions_HCHO", ""},
        {"me2co", "emissions_Me2CO", ""}, {"mecho", "emissions_MeCHO", ""}, {"nh3", "emissions_NH3", ""},
        {"no", "emissions_NO", ""}, {"meoh", "emissions_MeOH", ""}, {"no_aircrft", "emissions_NO_aircrft", ""}};
    for (const auto& e : em) {
      const std::string id = std::string("emiss_") + e[0] + "_ancil", time = std::string("em_") + e[0] + "_time",
                        field = std::string("emiss_") + e[0];
      emission_axis(time.c_str(), id.c_str(), field.c_str(), e[1], true);
    }
  }
  for (std::size_t i = 0; i < axes.size(); ++i) {
    Axis& a = axes[i];
    const Dur update = updating ? file_update_frequency(nml.path(), axis_file[i], s.dt) : Dur{};
    setup_axis(a, model_date, time_origin, update);
    // (setup_ancil_field's alt_mesh: the ozone and the aerosols are on the aerosol mesh when their files are)
    if (s.aerosol_mesh.ancil && (axis_file[i] == "ozone_ancil" || axis_file[i] == "aerosols_ancil"))
      for (AxisField& f : a.fields) f.aerosol_mesh = true;
    update_window(store, a, model.output.get(), aerosol_mesh);
    // (init_variable_fields is not given the lowest order flag: the start-up mapping has the namelist's recovery order)
    if (!restart) populate_axis(store, a, model_date, time_origin, updating, aerosol_mesh, false);  // (a restart does not populate: init_variable_fields does so only on the clock's initialisation)
  }

  // ----- 4. process_inputs_alg ------------------------------------------------------------------------------------
  const int nowned = store.nowned;
  if (!restart) {
  Fld& tile_fraction = store["tile_fraction"];
  Fld& tile_temperature = store["tile_temperature"];
  const auto multi_insert = [&](Fld& out, const Fld& in, const int start_ind, const int ndata) {
    multi_insert_cells(out, in, nowned, start_ind, ndata);
  };

  // invoke_0: process_land, then the land tile temperatures, sea-ice temperature and canopy water
  if (cold_start) {
  for (int c = 0; c < nowned; ++c) {
    const double lf = land_area_fraction.r[cell_base(land_area_fraction, c)];
    const std::size_t tl = cell_base(land_tile_fraction, c), tf = cell_base(tile_fraction, c);
    if (lf > 0.0) {
      double tot_land = 0.0;
      for (int i = 0; i < n_land; ++i) tot_land = tot_land + land_tile_fraction.r[tl + static_cast<std::size_t>(i)];
      for (int i = 0; i < n_land; ++i)
        tile_fraction.r[tf + static_cast<std::size_t>(i)] = land_tile_fraction.r[tl + static_cast<std::size_t>(i)] * lf / tot_land;
    } else {
      for (int i = 0; i < n_land; ++i) tile_fraction.r[tf + static_cast<std::size_t>(i)] = 0.0;
    }
    tile_fraction.r[tf + static_cast<std::size_t>(first_sea - 1)] = 1.0 - lf;
    for (int i = first_sea_ice; i <= first_sea_ice + n_sea_ice - 1; ++i) tile_fraction.r[tf + static_cast<std::size_t>(i - 1)] = 1.0 - lf;
  }
  multi_insert(tile_temperature, store["land_tile_temp"], 1, n_land);
  multi_insert(tile_temperature, store["tstar_sea_ice"], first_sea_ice, n_sea_ice);
  if (has("canopy_water")) multi_insert(store["canopy_water"], store["can_water_in"], 1, n_land);
  }  // cold_start

  // invoke_1: process_ssi, then the sea surface temperature
  process_ssi(tile_fraction, sea_ice_fraction, amip_ice_thick ? &store["sea_ice_thickness"] : nullptr, store["latitude"], nowned);
  multi_insert(tile_temperature, tstar_sea, first_sea, n_sea);

  // invoke_3: process_soil
  if (cold_start) process_soil();

  // invoke_4: the snow fields into the tiles, then process_snow
  if (cold_start || snow_surf) {
    multi_insert(store["tile_snow_mass"], store["tile_snow_mass_in"], 1, n_land);
    multi_insert(store["n_snow_layers"], store["n_snow_layers_in"], 1, n_land);
    multi_insert(store["snow_depth"], store["snow_depth_in"], 1, n_land);
    multi_insert(store["tile_snow_rgrain"], store["tile_snow_rgrain_in"], 1, n_land);
    multi_insert(store["snow_under_canopy"], store["snow_under_canopy_in"], 1, n_land);
    multi_insert(store["snowpack_density"], store["snowpack_density_in"], 1, n_land);

    namespace js = lfric::physics::jules_snow_mod;
    // jules_physics_init has set the layers' thicknesses and the tiles with canopy snow by now (the surface kernels' own calls come later)
    js::init_canopy_snow(nml);
    js::init_snow(nml);
    constexpr double snow_landice_min = 5.0e4, snow_icefree_max = 5.0e3, rgrain_icesheet = 150.0, snow_land_min = -1000.0;
    const double tm = 273.15;  // water_constants_mod
    const int can_model = lfric::physics::jules_vegetation_mod::can_model;
    const int ice = lfric::physics::jules_surface_types_mod::ice;
    Fld& mass = store["tile_snow_mass"];
    Fld& nsl = store["n_snow_layers"];
    Fld& canopy = store["snow_under_canopy"];
    Fld& density = store["snowpack_density"];
    Fld& depth = store["snow_depth"];
    Fld& thick = store["snow_layer_thickness"];
    Fld& ice_mass = store["snow_layer_ice_mass"];
    Fld& liq_mass = store["snow_layer_liq_mass"];
    Fld& temp = store["snow_layer_temp"];
    Fld& rgrain = store["snow_layer_rgrain"];
    const Fld& soil_t = store["soil_temperature"];
    if (thick.ndata != snow_lev_tile) throw std::runtime_error("ancillaries: snow layers per cell differ from the tiles' layers");
    const auto cansnow = [&](const int i) { return i >= 1 && static_cast<std::size_t>(i) <= js::cansnowtile.size() && js::cansnowtile[static_cast<std::size_t>(i - 1)]; };
    for (int c = 0; c < nowned; ++c) {
      const std::size_t t = cell_base(mass, c), sn = cell_base(thick, c), so = cell_base(soil_t, c);
      const auto rebuild_layers = [&](const int i) {
        for (int n = 1; n <= nsmax; ++n) {
          const std::size_t is = sn + static_cast<std::size_t>((i - 1) * nsmax + n - 1);
          thick.r[is] = js::dzsnow[n - 1];
          if (n == nsmax) {
            double sum = 0.0;
            for (int m = 1; m <= nsmax - 1; ++m) sum = sum + js::dzsnow[m - 1];
            thick.r[is] = depth.r[t + static_cast<std::size_t>(i - 1)] - sum;
          }
          ice_mass.r[is] = js::rho_snow_const * thick.r[is];
          liq_mass.r[is] = 0.0;
          temp.r[is] = std::min(soil_t.r[so], tm - 1.0);
          rgrain.r[is] = rgrain_icesheet;
        }
      };
      for (int i = 1; i <= n_land; ++i) {
        const std::size_t ti = t + static_cast<std::size_t>(i - 1);
        if (mass.r[ti] < 0.0 && mass.r[ti] > snow_land_min) mass.r[ti] = 0.0;
        if (i == ice) {
          if (mass.r[ti] >= 0.0 && mass.r[ti] < snow_landice_min) {
            if (nsl.i[ti] < nsmax) {
              mass.r[ti] = snow_landice_min;
              if (can_model == 4) canopy.r[ti] = 0.0;
              density.r[ti] = js::rho_snow_const;
              depth.r[ti] = snow_landice_min / js::rho_snow_const;
              nsl.i[ti] = nsmax;
              rebuild_layers(i);
            } else {
              const std::size_t is = sn + static_cast<std::size_t>((i - 1) * nsmax + nsmax - 1);
              const double d_snow_mass = snow_landice_min - mass.r[ti];
              const double d_snow_thick = d_snow_mass * thick.r[is] / (ice_mass.r[is] + liq_mass.r[is]);
              ice_mass.r[is] = ice_mass.r[is] + d_snow_mass;
              thick.r[is] = thick.r[is] + d_snow_thick;
              mass.r[ti] = snow_landice_min;
              depth.r[ti] = depth.r[ti] + d_snow_thick;
              density.r[ti] = snow_landice_min / depth.r[ti];
            }
          }
        } else if (mass.r[ti] > snow_icefree_max) {
          if (can_model == 4 && cansnow(i)) {
            mass.r[ti] = 0.0;
            canopy.r[ti] = snow_icefree_max;
          } else {
            mass.r[ti] = snow_icefree_max;
          }
          density.r[ti] = js::rho_snow_const;
          depth.r[ti] = snow_icefree_max / js::rho_snow_const;
          nsl.i[ti] = nsmax;
          rebuild_layers(i);
        }
      }
    }
  }

  // invoke_5: set_topography (socrates): slope angle, aspect and skyview; with topography 'horizon' the horizon angles are
  // limited by the slope of the cell and the skyview integrates over the n_horiz_ang directions (n_horizon_angle = 0 for slope)
  if (cold_start && (topography == "slope" || horizon) && has("slope_angle") && has("slope_aspect") && has("skyview")) {
    Fld& slope_angle = store["slope_angle"];
    Fld& slope_aspect = store["slope_aspect"];
    Fld& skyview = store["skyview"];
    const double pi = 4.0 * std::atan(1.0);
    const double eps = 2.220446049250313e-16;  // epsilon(1.0_RealExt)
    for (int c = 0; c < nowned; ++c) {
      const double gx = grad_x_orog->r[cell_base(*grad_x_orog, c)], gy = grad_y_orog->r[cell_base(*grad_y_orog, c)];
      const std::size_t i = cell_base(slope_angle, c);
      slope_angle.r[i] = std::atan(std::pow(gx * gx + gy * gy, 0.5));
      double work = gx;
      if (std::abs(gx) < eps) work = std::copysign(eps, gx);
      slope_aspect.r[cell_base(slope_aspect, c)] = pi - std::atan(gy / work) + std::copysign(pi / 2.0, work);
      double sky = 0.0;
      if (horizon) {
        // (n_layer = 1: the horizon_angle and horizon_aspect of direction k are the k-th values of the cell's blocks)
        double* ha = &store["horizon_angle"].r[cell_base(store["horizon_angle"], c)];
        double* hs = &store["horizon_aspect"].r[cell_base(store["horizon_aspect"], c)];
        const double sa = slope_angle.r[i], sp = slope_aspect.r[cell_base(slope_aspect, c)];
        // the surface horizon angle includes the self-shadowing of the slope of the cell in each direction
        for (int k = 0; k < n_horiz_ang; ++k)
          ha[k] = std::min(ha[k], std::atan2(1.0, -std::tan(sa) * std::cos(sp - hs[k])));
        for (int k = 0; k < n_horiz_ang; ++k) {
          const double t = std::cos(sa) * std::cos(ha[k]) + std::sin(sa) * std::sin(ha[k]) * std::cos(sp - hs[k]);
          sky = sky + 1.0 - t * t;
        }
        if (n_horiz_ang > 0) sky = sky / (double(n_horiz_ang) * std::cos(sa));
      }
      skyview.r[cell_base(skyview, c)] = sky;  // (no horizon angles with 'slope': the sum over n_ang = 0 directions)
    }
  }

  }  // !restart

  // (ancil_option 'updating' keeps the two ancillary-only fields the updates fill, and the time axes)
  for (const std::string& n : locals)
    if (!updating || (n != "tstar_sea" && n != "sea_ice_fraction")) store.erase(n);
  lfric::log_event("Gungho: Reading ancillaries from file ");
  if (!updating) return nullptr;
  auto impl = std::make_unique<Updater::Impl>();
  impl->axes = std::move(axes);
  impl->axis_file = std::move(axis_file);
  impl->start = start_date;
  impl->origin = time_origin;
  impl->dt = s.dt;
  impl->nowned = nowned;
  impl->output = model.output.get();
  impl->aerosol = aerosol_mesh;
  impl->lowest_order = s.aerosol_mesh.on() && s.aerosol_mesh.lowest_order;
  impl->amip_ice_thick = amip_ice_thick;
  impl->surface_jules = nml.get_string("section_choice", "surface", "") == "jules";
  return std::make_shared<Updater>(std::move(impl));
}

// init_ancils_mod's create_fd_ancils_idealised and gungho_init_fields' ancil_option_idealised: each field read as it is. (n2o, o3 and the
// CFCs have no such ancillary; init_variable_fields finds no time axis.)
void read_idealised_fields(const Model& model, atm::Store& store, const lfric::NamelistFile& nml) {
  if (!model.output) throw std::runtime_error("ancillaries: ancil_option 'idealised' needs XIOS (use_xios_io)");
  log_event("Gungho: Reading ancillaries from file ");
  const auto read = [&](const std::string& name) {
    if (!usable(store, name)) throw std::runtime_error("ancillaries: the field " + name + " is not allocated");
    fill_xios(store[name], *model.output, name, store.nowned);
  };
  for (const char* gas : {"ch4", "co", "co2", "h2", "h2o", "hcn", "he", "n2", "nh3", "o2", "so2", "cs", "k", "li", "na", "rb", "tio", "vo"})
    if (nml.get_string("radiative_gases", std::string(gas) + "_rad_opt", "off") == "ancil") read(gas);
  if (int_flux_from_file(nml)) read("internal_flux");
}

}  // namespace gungho_model::ancil
