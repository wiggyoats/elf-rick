// The physics fields of ancil_option 'fixed' with a start dump: see ancil.hpp.
//
// Order as lfric_atm's gungho_init_fields: init_fd_prognostics_dump's extra reads (soil, tile temperatures, canopy
// water, sea ice, snow), init_variable_fields (the time-varying ancillaries on their yearly interpolating axes),
// read_state (the static ancillaries), then process_inputs_alg's kernels.
#include <netcdf.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/ancil.hpp"
#include "infrastructure/log.hpp"
#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/um/modules/nlsizes_namelist_mod.hpp"

namespace gungho_model::ancil {

using atm::Fld;
using lfric::log_event;
namespace jc = lfric::physics::jules_control_init_mod;

namespace {

// ---------------------------------------------------------------------------------------------------------------
// Dates: the Gregorian calendar XIOS keeps, as seconds (the differences seconds_from_date takes)

long long days_from_civil(long long y, int m, int d) {
  y -= m <= 2;
  const long long era = (y >= 0 ? y : y - 399) / 400;
  const long long yoe = y - era * 400;
  const long long doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const long long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return era * 146097 + doe - 719468;
}

void civil_from_days(long long z, int& y, int& m, int& d) {
  z += 719468;
  const long long era = (z >= 0 ? z : z - 146096) / 146097;
  const long long doe = z - era * 146097;
  const long long yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  const long long yy = yoe + era * 400;
  const long long doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
  const long long mp = (5 * doy + 2) / 153;
  d = static_cast<int>(doy - (153 * mp + 2) / 5 + 1);
  m = static_cast<int>(mp < 10 ? mp + 3 : mp - 9);
  y = static_cast<int>(yy + (m <= 2));
}

struct Date {
  int year = 0, month = 1, day = 1;
  double sod = 0.0;  // seconds into the day
  double seconds() const { return static_cast<double>(days_from_civil(year, month, day)) * 86400.0 + sod; }
};

Date date_from_seconds(const double total) {
  const long long days = static_cast<long long>(std::floor(total / 86400.0));
  Date d;
  civil_from_days(days, d.year, d.month, d.day);
  d.sod = total - static_cast<double>(days) * 86400.0;
  return d;
}

// "2021-03-24 00:00:00" (the CF reference date or the namelist's calendar date)
Date parse_date(const std::string& s) {
  int y = 0, mo = 0, d = 0, h = 0, mi = 0, sec = 0;
  if (std::sscanf(s.c_str(), "%d-%d-%d %d:%d:%d", &y, &mo, &d, &h, &mi, &sec) < 3)
    throw std::runtime_error("ancillary: cannot read the date '" + s + "'");
  Date r;
  r.year = y;
  r.month = mo;
  r.day = d;
  r.sod = h * 3600.0 + mi * 60.0 + sec;
  return r;
}

void check(const int status, const std::string& what) {
  if (status != NC_NOERR) throw std::runtime_error("ancillary: NetCDF error (" + what + "): " + nc_strerror(status));
}

// read_time_data: the file's "time" variable as dates (units 'seconds', 'hours' or 'days' since a reference date)
std::vector<Date> read_time_data(const std::string& path) {
  int ncid = 0, varid = 0, dimid = 0;
  check(nc_open(path.c_str(), NC_NOWRITE, &ncid), "open " + path);
  if (nc_inq_varid(ncid, "time", &varid) != NC_NOERR)
    throw std::runtime_error("ancillary: " + path + " has no time variable (a month_number axis is not ported)");
  std::size_t len = 0;
  check(nc_inq_vardimid(ncid, varid, &dimid), "time dimension");
  check(nc_inq_dimlen(ncid, dimid, &len), "time length");
  std::vector<double> values(len);
  check(nc_get_var_double(ncid, varid, values.data()), "time");
  std::size_t alen = 0;
  check(nc_inq_attlen(ncid, varid, "units", &alen), "time units");
  std::string units(alen, '\0');
  check(nc_get_att_text(ncid, varid, "units", units.data()), "time units");
  check(nc_close(ncid), "close");
  const std::size_t since = units.find(" since ");
  if (since == std::string::npos) throw std::runtime_error("ancillary: odd time units '" + units + "' in " + path);
  const std::string unit = units.substr(0, since);
  double unit_seconds = 0.0;
  if (unit == "seconds") unit_seconds = 1.0;
  else if (unit == "hours") unit_seconds = 3600.0;
  else if (unit == "days") unit_seconds = 86400.0;
  else throw std::runtime_error("ancillary: time units '" + unit + "' of " + path + " are not ported");
  const double ref = parse_date(units.substr(since + 7)).seconds();
  std::vector<Date> dates;
  for (const double v : values) dates.push_back(date_from_seconds(ref + v * unit_seconds));
  return dates;
}

// ---------------------------------------------------------------------------------------------------------------
// A time axis (lfric_xios_time_axis_mod) that is yearly and interpolating, read once at start-up: align() rotates the
// file's records (shifting the year) until the first is at or before the model date and the second after it.
struct Window {
  int rec1 = 0, rec2 = 0;  // zero-based records of the file
  double window_dt = 0.0, window_time = 0.0;
};

Window align_yearly(const std::string& path, const Date& model_date, const Date& time_origin) {
  std::vector<Date> td = read_time_data(path);
  std::vector<int> index(td.size());
  for (std::size_t i = 0; i < index.size(); ++i) index[i] = static_cast<int>(i);
  const double model = model_date.seconds();
  const auto shift_forward = [&]() {
    td[0].year += 1;
    std::rotate(td.begin(), td.begin() + 1, td.end());
    std::rotate(index.begin(), index.begin() + 1, index.end());
  };
  for (std::size_t i = 0; i < td.size(); ++i) {
    const int shift = model_date.year - td[0].year - 1;
    for (Date& d : td) d.year += shift;
  }
  bool found = false;
  for (std::size_t i = 0; i < td.size() * 2; ++i) {
    if (td[0].seconds() <= model && model < td[1].seconds()) {
      found = true;
      break;
    }
    shift_forward();
  }
  if (!found) throw std::runtime_error("ancillary: cannot align the yearly time axis of " + path);
  // seconds_from_date: a date before the time origin in another year is shifted by whole years of the Gregorian
  // calendar; the dates of one year need no shift
  const auto secs = [&](const Date& d) {
    if (d.seconds() < time_origin.seconds() && d.year != time_origin.year)
      throw std::runtime_error("ancillary: seconds_from_date for a date of another year is not ported");
    return d.seconds();
  };
  Window w;
  w.rec1 = index[0];
  w.rec2 = index[1];
  w.window_dt = secs(td[1]) - secs(td[0]);
  w.window_time = secs(model_date) - secs(td[0]);
  return w;
}

// interp_field_1d: dData = f2 - f1; gradient = dt_recip dData; gradient = window_time gradient; f1 + gradient
double interpolate(const Window& w, const double f1, const double f2) {
  const double dt_recip = 1.0 / w.window_dt;
  const double d_data = f2 - f1;
  double gradient = dt_recip * d_data;
  gradient = w.window_time * gradient;
  return f1 + gradient;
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

// Sets every local cell's values from value(k, gid)
void fill(Fld& f, const std::function<double(std::size_t k, std::size_t gid)>& value) {
  const lfric::Mesh& mesh = f.fs->mesh();
  const int nk = nvalues(f);
  for (int c = 0; c < mesh.ncells_2d(); ++c) {
    const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(c));
    for (int k = 0; k < nk; ++k) {
      const std::size_t i = index_of(f, c, k);
      if (f.is_int)
        f.i[i] = static_cast<std::int32_t>(value(static_cast<std::size_t>(k), gid));
      else
        f.r[i] = value(static_cast<std::size_t>(k), gid);
    }
  }
}

std::size_t nface_of(const Fld& f) { return static_cast<std::size_t>(f.fs->mesh().local_mesh().ncells_global); }

// A variable of dimensions (cells) or (values, cells) into a field
void fill_static(Fld& f, const Variable& v, const std::string& what) {
  const std::size_t nk = static_cast<std::size_t>(nvalues(f)), nface = nface_of(f);
  if (v.dims.back() != nface || v.values.size() != nk * nface)
    throw std::runtime_error("ancillary: " + what + " does not match the field " + f.name);
  fill(f, [&](const std::size_t k, const std::size_t gid) { return v.values[k * nface + gid]; });
}

// A time-varying variable (time, values, cells) or, with `values_first`, (values, time, cells), at the window's
// two records, interpolated in time
void fill_time(Fld& f, const Variable& v, const Window& w, const bool values_first, const std::string& what) {
  const std::size_t nk = static_cast<std::size_t>(nvalues(f)), nface = nface_of(f);
  std::size_t nt = 0;
  if (v.dims.size() == 3) nt = values_first ? v.dims[1] : v.dims[0];
  else nt = v.dims.size() == 2 ? v.dims[0] : 0;
  const bool none = v.dims.size() == 2;  // (time, cells): one value per cell
  if (v.dims.back() != nface || nt == 0 || v.values.size() != nt * nk * nface ||
      (none && nk != 1) || (v.dims.size() == 3 && (values_first ? v.dims[0] : v.dims[1]) != nk))
    throw std::runtime_error("ancillary: " + what + " does not match the field " + f.name);
  const auto at = [&](const int rec, const std::size_t k, const std::size_t gid) {
    const std::size_t r = static_cast<std::size_t>(rec);
    return values_first ? v.values[(k * nt + r) * nface + gid] : v.values[(r * nk + k) * nface + gid];
  };
  fill(f, [&](const std::size_t k, const std::size_t gid) { return interpolate(w, at(w.rec1, k, gid), at(w.rec2, k, gid)); });
}

}  // namespace

void init_physics_fields(const Model& model, atm::Store& store, const lfric::NamelistFile& nml,
                         const std::function<void()>& process_soil) {
  const Settings& s = model.settings;
  using lfric::physics::jules_snow_mod::nsmax;

  // The configuration this port covers (the Fortran's other branches are not ported)
  if (nml.get_logical("jules_surface", "l_urban2t", false)) throw std::runtime_error("ancillaries: l_urban2t is not ported");
  if (nml.get_logical("jules_radiation", "l_albedo_obs", false)) throw std::runtime_error("ancillaries: l_albedo_obs is not ported");
  if (nml.get_string("initialization", "snow_source", "start_dump") != "start_dump")
    throw std::runtime_error("ancillaries: snow_source other than the start dump is not ported");
  if (nml.get_string("initialization", "sst_source", "ancillary") != "ancillary" ||
      nml.get_string("initialization", "sea_ice_source", "ancillary") != "ancillary")
    throw std::runtime_error("ancillaries: sst_source and sea_ice_source other than ancillary are not ported");
  for (const char* k : {"coarse_aerosol_ancil", "coarse_ozone_ancil", "coarse_orography_ancil"})
    if (nml.get_logical("initialization", k, false)) throw std::runtime_error(std::string("ancillaries: ") + k + " is not ported");
  const std::string glomap = nml.get_string("aerosol", "glomap_mode", "off");
  if (glomap != "dust_and_clim" && glomap != "climatology" && glomap != "off")
    throw std::runtime_error("ancillaries: glomap_mode '" + glomap + "' is not ported");
  if (nml.get_logical("aerosol", "murk", false)) throw std::runtime_error("ancillaries: murk is not ported");
  const std::string topography = nml.get_string("radiation", "topography", "flat");
  if (topography == "horizon") throw std::runtime_error("ancillaries: topography 'horizon' is not ported");
  const bool amip_ice_thick = nml.get_logical("jules_sea_seaice", "amip_ice_thick", false);
  if (amip_ice_thick) throw std::runtime_error("ancillaries: amip_ice_thick is not ported");
  const bool l_couple_sea_ice = false;  // (derived_config: no coupling in this port)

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

  // ----- 1. init_fd_prognostics_dump: the dump's extra variables ------------------------------------------------
  const std::string& dump = s.start_dump.path;
  {
    const struct { const char* var; const char* field; } in_place[] = {
        {"dd_mf_cb", "dd_mf_cb"}, {"soil_sat_frac", "soil_sat_frac"}, {"water_table", "water_table"},
        {"wetness_under_soil", "wetness_under_soil"}, {"soil_temperature", "soil_temperature"},
        {"soil_moisture", "soil_moisture"}, {"surface_conductance", "surface_conductance"}, {"snow_soot", "snow_soot"},
        {"sea_ice_temperature", "sea_ice_temperature"},
        {"tile_snow_layer_thickness", "snow_layer_thickness"}, {"tile_snow_layer_ice_mass", "snow_layer_ice_mass"},
        {"tile_snow_layer_liq_mass", "snow_layer_liq_mass"}, {"tile_snow_layer_temp", "snow_layer_temp"},
        {"tile_snow_layer_rgrain", "snow_layer_rgrain"}};
    for (const auto& e : in_place)
      if (has(e.field)) fill_static(store[e.field], read_variable(dump, e.var), std::string("dump variable ") + e.var);
    // the fields only process_inputs reads
    const struct { const char* var; const char* field; int ndata; } extra[] = {
        {"tile_canopy_water", "can_water_in", 0}, {"tile_temperature", "land_tile_temp", 0},
        {"tstar_sea_ice", "tstar_sea_ice", 1}, {"tile_snow_mass", "tile_snow_mass_in", 0},
        {"tile_n_snow_layers", "n_snow_layers_in", 0}, {"tile_snow_depth", "snow_depth_in", 0},
        {"tile_snow_rgrain", "tile_snow_rgrain_in", 0}, {"tile_snow_under_canopy", "snow_under_canopy_in", 0},
        {"tile_snowpack_density", "snowpack_density_in", 0}};
    for (const auto& e : extra) fill_static(local(e.field, e.ndata ? e.ndata : n_land), read_variable(dump, e.var), std::string("dump variable ") + e.var);
  }

  // ----- 2. read_state: the static ancillaries --------------------------------------------------------------------
  const auto path = [&](const char* key) { return file_path(s, key); };
  const auto static_field = [&](const char* field, const char* key, const char* variable) {
    if (!has(field)) return;
    fill_static(store[field], read_variable(path(key), variable), std::string(field) + " from " + variable);
  };
  const auto static_local = [&](const char* field, const int ndata, const char* key, const char* variable) -> Fld& {
    Fld& f = local(field, ndata);
    fill_static(f, read_variable(path(key), variable), std::string(field) + " from " + variable);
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
  if (topography == "slope") {
    grad_x_orog = &static_local("grad_x_orog", 1, "orography_subgrid_ancil_path", "m01s00i005");
    grad_y_orog = &static_local("grad_y_orog", 1, "orography_subgrid_ancil_path", "m01s00i006");
  }
  if (glomap == "dust_and_clim") {
    static_field("soil_clay", "soil_dust_ancil_path", "volume_fraction_of_clay_in_soil");
    static_field("soil_sand", "soil_dust_ancil_path", "volume_fraction_of_sand_in_soil");
    static_field("dust_mrel", "soil_dust_ancil_path", "mass_fraction_of_dust_in_size_bins");
  }

  // ----- 3. init_variable_fields: the time-varying ancillaries at the model start date ------------------------------
  const Date model_date = parse_date(nml.get_string("time", "calendar_start"));
  const Date time_origin = parse_date(nml.get_string("time", "calendar_origin"));
  const auto window = [&](const char* key) { return align_yearly(path(key), model_date, time_origin); };
  {
    const Window w = window("plant_func_ancil_path");
    const std::string p = path("plant_func_ancil_path");
    for (const char* name : {"canopy_height", "leaf_area_index"})
      if (has(name)) fill_time(store[name], read_variable(p, name), w, true, name);
  }
  if (nml.get_logical("jules_radiation", "l_sea_alb_var_chl", false) && has("chloro_sea")) {
    const Window w = window("sea_ancil_path");
    fill_time(store["chloro_sea"], read_variable(path("sea_ancil_path"), "mass_concentration_of_chlorophyll_a_in_sea_water"), w,
              false, "chloro_sea");
  }
  Fld& tstar_sea = local("tstar_sea", 1);
  fill_time(tstar_sea, read_variable(path("sst_ancil_path"), "surface_temperature"), window("sst_ancil_path"), false, "tstar_sea");
  Fld& sea_ice_fraction = local("sea_ice_fraction", n_sea_ice);
  {
    const Window w = window("sea_ice_ancil_path");
    const std::string p = path("sea_ice_ancil_path");
    fill_time(sea_ice_fraction, read_variable(p, "sea_ice_area_fraction"), w, false, "sea_ice_fraction");
    if (!amip_ice_thick && has("sea_ice_thickness"))
      fill_time(store["sea_ice_thickness"], read_variable(p, "sea_ice_thickness"), w, false, "sea_ice_thickness");
  }
  if (has("ozone")) {
    fill_time(store["ozone"], read_variable(path("ozone_ancil_path"), "mass_fraction_of_ozone_in_air"), window("ozone_ancil_path"),
              false, "ozone");
  }
  if (glomap == "dust_and_clim" || glomap == "climatology") {
    const Window w = window("aerosols_ancil_path");
    const std::string p = path("aerosols_ancil_path");
    static const std::pair<const char*, const char*> aerosols[] = {
        {"n_ait_sol", "AiSo___103"}, {"ait_sol_su", "AiSoSU_104"}, {"ait_sol_bc", "AiSoBC_105"}, {"ait_sol_om", "AiSoOC_106"},
        {"n_acc_sol", "AcSo___107"}, {"acc_sol_su", "AcSoSU_108"}, {"acc_sol_bc", "AcSoBC_109"}, {"acc_sol_om", "AcSoOC_110"},
        {"acc_sol_ss", "AcSoSS_111"}, {"n_cor_sol", "CoSo___113"}, {"cor_sol_su", "CoSoSU_114"}, {"cor_sol_bc", "CoSoBC_115"},
        {"cor_sol_om", "CoSoOC_116"}, {"cor_sol_ss", "CoSoSS_117"}, {"n_ait_ins", "AiIn___119"}, {"ait_ins_bc", "AiInBC_120"},
        {"ait_ins_om", "AiInOC_121"}};
    for (const auto& a : aerosols)
      if (has(a.first)) fill_time(store[a.first], read_variable(p, a.second), w, false, a.first);
  }

  // ----- 4. process_inputs_alg ------------------------------------------------------------------------------------
  const int nowned = store.nowned;
  Fld& tile_fraction = store["tile_fraction"];
  Fld& tile_temperature = store["tile_temperature"];
  const auto cell_base = [&](const Fld& f, const int c) { return static_cast<std::size_t>(f.fs->dofmap_host(c, 0)) * static_cast<std::size_t>(f.ndata); };
  const auto multi_insert = [&](Fld& out, const Fld& in, const int start_ind, const int ndata) {
    for (int c = 0; c < nowned; ++c)
      for (int i = 0; i < ndata; ++i) {
        const std::size_t o = cell_base(out, c) + static_cast<std::size_t>(i + start_ind - 1), n = cell_base(in, c) + static_cast<std::size_t>(i);
        if (out.is_int) out.i[o] = static_cast<std::int32_t>(in.r[n]);
        else out.r[o] = in.r[n];
      }
  };

  // invoke_0: process_land, then the land tile temperatures, sea-ice temperature and canopy water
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

  // invoke_1: process_ssi, then the sea surface temperature
  {
    const double min_sea_ice_frac = l_couple_sea_ice ? 0.0 : 0.1;
    Fld* sea_ice_thickness = has("sea_ice_thickness") ? &store["sea_ice_thickness"] : nullptr;
    (void)sea_ice_thickness;  // (only written with amip_ice_thick)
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
    }
    multi_insert(tile_temperature, tstar_sea, first_sea, n_sea);
  }

  // invoke_3: process_soil
  process_soil();

  // invoke_4: the snow fields into the tiles, then process_snow
  {
    multi_insert(store["tile_snow_mass"], store["tile_snow_mass_in"], 1, n_land);
    multi_insert(store["n_snow_layers"], store["n_snow_layers_in"], 1, n_land);
    multi_insert(store["snow_depth"], store["snow_depth_in"], 1, n_land);
    multi_insert(store["tile_snow_rgrain"], store["tile_snow_rgrain_in"], 1, n_land);
    multi_insert(store["snow_under_canopy"], store["snow_under_canopy_in"], 1, n_land);
    multi_insert(store["snowpack_density"], store["snowpack_density_in"], 1, n_land);

    namespace js = lfric::physics::jules_snow_mod;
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

  // invoke_5: set_topography (socrates), for topography 'slope': n_horizon_angle = n_horizon_layer = 0
  if (topography == "slope" && has("slope_angle") && has("slope_aspect") && has("skyview")) {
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
      skyview.r[cell_base(skyview, c)] = 0.0;  // (no horizon angles: the sum over n_ang = 0 directions)
    }
  }

  for (const std::string& n : locals) store.erase(n);
  lfric::log_event("Gungho: Reading ancillaries from file ");
}

}  // namespace gungho_model::ancil
