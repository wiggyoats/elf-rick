// The incremental analysis update: see iau.hpp.
//
// A port of iau_main_alg, update_iau_alg (calc_total_inc_alg, add_iau_inc, iau_humidity_inc, iau_pc2_assimilation,
// iau_humidity_checks, dry_rho and level_one_temp_alg), the multifile reads of iau_multifile_io_mod, and add_surf_inc_alg and
// update_iau_sst_alg. The kernels of the iau directory are written here: q_limit_test, iau_pc2_cff, pc2_homog_iau,
// saturation_limit, tropopause_limits, level_one_temp_inc, surf_inc_update and limit_soil_moist.
#include "apps/gungho_model/iau.hpp"

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/ancil.hpp"
#include "apps/gungho_model/atm_physics.hpp"
#include "apps/gungho_model/column_physics.hpp"
#include "apps/gungho_model/physics.hpp"
#include "apps/gungho_model/physics_kernels.hpp"
#include "infrastructure/fortran_format.hpp"
#include "io/output.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "infrastructure/parallel.hpp"
#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/kernels/locate_tropopause.hpp"
#include "physics/kernels/pc2_checks.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/gen_phys_inputs_mod.hpp"
#include "physics/um/modules/pc2_checks_options_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/pc2_homog_plus_turb.hpp"
#include "physics/um/qsat_mod.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"

namespace gungho_model {

using namespace lfric;
namespace anc = ancil;

// One of the field collections of the IAU (create_iau_fields_mod): the increments of u and v (on W3), q, qcl, qcf and theta
// (Wtheta), exner and the density (the wet density times r squared, or the dry density: iau_wet_density; W3). A collection
// the model has removed from its depository (remove_field_collection) is not alive.
struct IncSet {
  Field u, v, q, qcl, qcf, theta, exner, rho;
  bool alive = false;
};

// The collections: "iau_fields" (the analysis increments), "iau_pert_fields", "iau_addinf_fields" and "iau_bcorr_fields", and the
// land-surface and SST increments ("iau_surf_fields", "iau_sst_fields": made in the atmosphere's store, of one value per
// cell of the tiles, soil levels or snow layers they are on)
struct IauState {
  IncSet ainc, pert, addinf, bcorr;
  atm::Fld soil_temperature, soil_moisture, snow_layer_temp, tile_temperature, tstar_sea;
  bool surf_alive = false, sst_alive = false;
};

namespace {

double* P(const Field& f) { return f.data().data(); }
std::size_t N(const Field& f) { return f.data().extent(0); }

// A (levels, cells) variable of the file into a W3 or Wtheta field, by global cell id.
void fill_cells(const Field& f, const anc::Variable& v, const std::string& what) {
  const FunctionSpace& fs = f.fs();
  const Mesh& mesh = fs.mesh();
  const std::size_t nface = static_cast<std::size_t>(mesh.local_mesh().ncells_global);
  const std::size_t nlev = static_cast<std::size_t>(fs.kind() == FsKind::Wtheta ? mesh.nlayers() + 1 : mesh.nlayers());
  if (v.dims.size() != 2 || v.dims[0] != nlev || v.dims[1] != nface)
    throw std::runtime_error("iau file: " + what + " is not (" + std::to_string(nlev) + " levels, " + std::to_string(nface) + " cells)");
  double* d = P(f);
  for (std::size_t i = 0; i < N(f); ++i) d[i] = 0.0;
  for (int cell = 0; cell < mesh.ncells_2d(); ++cell) {
    const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(cell));
    const int base = fs.dofmap_host(cell, 0);
    for (std::size_t k = 0; k < nlev; ++k) d[base + k] = v.values[k * nface + gid];
  }
  f.set_dirty();
}

// The names of the increments' variables: the suite's "iau" file names them for the analysis fields (u_in_w3, ..., rho_r2),
// and the files read through the field collections ("iau_pert", and the multifile reads) by the LFRic field names
struct VariableNames {
  std::string u, v, q, qcf, qcl, theta, exner, rho;
};
VariableNames file_names(const bool wet) {
  return {"u_in_w3", "v_in_w3", "q", "qcf", "qcl", "theta", "exner", wet ? "rho_r2" : "rho"};
}
VariableNames field_names(const bool wet) {
  return {"u_in_w3_inc", "v_in_w3_inc", "q_inc", "qcf_inc", "qcl_inc", "theta_inc", "exner_inc", wet ? "rho_r2_inc" : "rho_inc"};
}

// create_iau_fields: the (unset) fields of a collection, named prefix + "u_in_w3" + suffix ...
IncSet make_set(Model& model, const std::string& prefix, const std::string& suffix) {
  const bool wet = model.settings.iau.wet_density;
  const auto wth = model.fs(FsKind::Wtheta);
  const auto w3 = model.fs(FsKind::W3);
  IncSet st;
  const auto nm = [&](const std::string& n) { return prefix + n + suffix; };
  st.u = Field(w3, nm("u_in_w3"));
  st.v = Field(w3, nm("v_in_w3"));
  st.q = Field(wth, nm("q"));
  st.qcl = Field(wth, nm("qcl"));
  st.qcf = Field(wth, nm("qcf"));
  st.theta = Field(wth, nm("theta"));
  st.exner = Field(w3, nm("exner"));
  st.rho = Field(w3, nm(wet ? "rho_r2" : "rho"));
  st.alive = true;
  return st;
}

// The read of a collection's fields from a file: u, v, q, qcf, qcl, theta, exner and the density (read_state; a field the
// reading overwrites keeps nothing of the earlier file)
void read_set(IncSet& st, const std::string& path, const VariableNames& v, const bool log_reads) {
  const auto read = [&](const Field& f, const std::string& variable) {
    if (log_reads) log_event("Reading " + f.name());
    fill_cells(f, anc::read_variable(path, variable), variable);
  };
  read(st.u, v.u);
  read(st.v, v.v);
  read(st.q, v.q);
  read(st.qcf, v.qcf);
  read(st.qcl, v.qcl);
  read(st.theta, v.theta);
  read(st.exner, v.exner);
  read(st.rho, v.rho);
}

// read_state of a collection through XIOS (read_field_generic, each field's XIOS id its name): the owned dofs of each field, in
// the collection's order; the halos are left as they were
void read_set_xios(Model& model, IncSet& st, const bool log_reads) {
  lfric::io::Output& out = *model.output;
  for (const Field* f : {&st.u, &st.v, &st.q, &st.qcf, &st.qcl, &st.theta, &st.exner, &st.rho}) {
    if (log_reads) log_event("Reading " + f->name());
    if (!out.field_valid(f->name())) throw std::runtime_error("iau: no XIOS field '" + f->name() + "' to read the increments into (not in lfric_atm's XML)");
    out.read_field(f->name(), *f);
  }
}

// The multifile reads (iau_firstfile_io, step_multifile_io): the collection's fields read from `path` in an XIOS context of
// their own, "multifile_context_<name>", made with the step calendar starting at the model clock's step
void read_set_context(Model& model, IncSet& st, const std::string& name, const std::string& xios_id, const std::string& path, const int step) {
  std::vector<lfric::io::Output::ContextField> fields;
  for (const Field* f : {&st.u, &st.v, &st.q, &st.qcf, &st.qcl, &st.theta, &st.exner, &st.rho}) fields.push_back({f->name(), f});
  model.output->read_in_context("multifile_context_" + name, xios_id, path, step, fields);
}

void dump_set(const char* tag, const IncSet& st) {
  for (const Field* f : {&st.u, &st.v, &st.q, &st.qcf, &st.qcl, &st.theta, &st.exner, &st.rho}) lfric::io::dump_read_field(tag, f->name(), *f);
}

// log_field_minmax at INFO for the increments, in print_minmax_iau's order
void print_minmax_iau(const IncSet& st, const bool wet) {
  log_field_minmax(LogLevel::Info, "theta_inc", st.theta);
  log_field_minmax(LogLevel::Info, "exner_inc", st.exner);
  log_field_minmax(LogLevel::Info, "u_in_w3_inc", st.u);
  log_field_minmax(LogLevel::Info, "v_in_w3_inc", st.v);
  log_field_minmax(LogLevel::Info, "q_inc", st.q);
  log_field_minmax(LogLevel::Info, "qcl_inc", st.qcl);
  log_field_minmax(LogLevel::Info, "qcf_inc", st.qcf);
  log_field_minmax(LogLevel::Info, wet ? "rho_r2_inc" : "rho_inc", st.rho);
}

// calc_iau_weight
double iau_weight(const Model& model, const bool tendency) {
  const Settings::Iau& iau = model.settings.iau;
  const double dt = model.settings.dt;
  if (iau.mode == "instantaneous" && !tendency) return 1.0;
  if (tendency) return dt;
  return 1.0 / double(physics::fnint(iau.window_length / dt) + 1);
}

// calc_iau_ts_num: the step a time (seconds from the start of the run) falls on
int iau_ts_num(const Model& model, const int time) { return physics::fnint(time / model.settings.dt) + 1; }

// calc_iau_ts_end
int iau_ts_end(const Model& model) {
  const Settings::Iau& iau = model.settings.iau;
  return iau.ts_start + iau_ts_num(model, iau.window_length) - 1;
}

// q_limit_test_kernel
void q_limit_test(int nl, double* q, double* qcl, double* qcf, double* area, double* bulk, double* frozen, double* liquid) {
  constexpr double zero = 0.0, qmin = 1.0e-08, tol = 0.0;
  for (int k = 0; k <= nl; ++k) {
    if (q[k] < qmin) q[k] = qmin;
    if (qcl[k] <= zero) {
      qcl[k] = zero;
      liquid[k] = zero;
      if (qcf[k] <= tol) {
        area[k] = zero;
        bulk[k] = zero;
      }
    }
    if (qcf[k] <= zero) {
      qcf[k] = zero;
      frozen[k] = zero;
      if (qcl[k] <= tol) {
        area[k] = zero;
        bulk[k] = zero;
      }
    }
    if (liquid[k] == zero && frozen[k] == zero) {
      area[k] = zero;
      bulk[k] = zero;
    }
  }
}

// iau_pc2_cff_kernel
void iau_pc2_cff(int nl, const double* qcf, const double* del_qcf, double* bcf, double* cfl, double* cff) {
  constexpr double qcf0 = 1.0e-04;
  for (int k = 0; k <= nl; ++k) {
    if (del_qcf[k] != 0.0) {
      double del_cff = del_qcf[k] / (qcf[k] + (1.0 - cff[k]) * qcf0);
      del_cff = physics::fmax2(physics::fmin2(del_cff, 1.0 - cff[k]), -cff[k]);
      double bcf_correction;
      if (del_cff > 0.0 && cff[k] < 1.0) {
        bcf_correction = physics::fmin2(del_cff, 1.0 - bcf[k]);
      } else if (del_cff < 0.0 && cff[k] > 0.0) {
        bcf_correction = physics::fmax2(del_cff, cfl[k] - bcf[k]);
      } else {
        bcf_correction = 0.0;
      }
      bcf[k] = bcf[k] + bcf_correction;
      bcf[k] = physics::fmax2(physics::fmin2(bcf[k], 1.0), 0.0);
      cff[k] = cff[k] + del_cff;
      cff[k] = physics::fmax2(physics::fmin2(cff[k], 1.0), 0.0);
      cfl[k] = physics::fmax2(physics::fmin2(cfl[k], 1.0), 0.0);
    }
  }
}

// pc2_homog_iau_kernel: the arguments are the column's values (index k of the Fortran's map(1) + k), with the earlier
// theta in theta and the forcings the change the increments made.
void pc2_homog_iau(int nl, const double* mv, const double* ml, const double* cfl, const double* cff, const double* bcf,
                   const double* theta, const double* exner, const double* exner_earlier, const double* dtheta_forcing,
                   const double* dqv_forcing, const double* dqcl_forcing, double* dtheta_inc, double* dqv_inc,
                   double* dqcl_inc, double* dcfl_inc, double* dbcf_inc, double dt) {
  using physics::planet_constants_mod::kappa;
  using physics::planet_constants_mod::p_zero;
  const int model_levels = nl;
  std::vector<double> qv_work(nl), qcl_work(nl), cfl_work(nl), cff_work(nl), bcf_work(nl), theta_work(nl), pressure(nl),
      dtdt(nl), dqdt(nl), dldt(nl), dpdt(nl), t_earlier(nl), p_earlier(nl);
  for (int k = 1; k <= model_levels; ++k) {
    const int kk = k - 1;
    t_earlier[kk] = theta[k] * exner_earlier[k];
    const double t_work = (theta[k] + dtheta_forcing[k]) * exner[k];
    dtdt[kk] = t_work - t_earlier[kk];
    p_earlier[kk] = p_zero * physics::frpow(exner_earlier[k], 1.0 / kappa);
    pressure[kk] = p_zero * physics::frpow(exner[k], 1.0 / kappa);
    dpdt[kk] = pressure[kk] - p_earlier[kk];
    dqdt[kk] = dqv_forcing[k];
    dldt[kk] = dqcl_forcing[k];
    qv_work[kk] = mv[k];
    qcl_work[kk] = ml[k];
    cfl_work[kk] = cfl[k];
    cff_work[kk] = cff[k];
    bcf_work[kk] = bcf[k];
  }
  physics::pc2_homog_plus_turb(p_earlier.data(), model_levels, dt, t_earlier.data(), bcf_work.data(), cfl_work.data(),
                               cff_work.data(), qv_work.data(), qcl_work.data(), dtdt.data(), dqdt.data(), dldt.data(),
                               dpdt.data(), 0.0, 0.0, physics::gen_phys_inputs_mod::l_mr_physics);
  for (int k = 1; k <= model_levels; ++k) {
    const int kk = k - 1;
    theta_work[kk] = t_earlier[kk] / exner[k];
    dtheta_inc[k] = (theta_work[kk] - theta[k]) - (dtdt[kk] / exner[k]);
    dqv_inc[k] = (qv_work[kk] - mv[k]) - dqdt[kk];
    dqcl_inc[k] = (qcl_work[kk] - ml[k]) - dldt[kk];
    dcfl_inc[k] = cfl_work[kk] - cfl[k];
    dbcf_inc[k] = bcf_work[kk] - bcf[k];
  }
  dtheta_inc[0] = dtheta_inc[1];
  dqv_inc[0] = dqv_inc[1];
  dqcl_inc[0] = dqcl_inc[1];
  dcfl_inc[0] = dcfl_inc[1];
  dbcf_inc[0] = dbcf_inc[1];
}

// A copy of a field's values (copy_field_properties and setval_X)
Field copy_of(const Field& f, const std::string& name) {
  Field c(f.fs_ptr(), name);
  builtins::setval_X(c, f);
  return c;
}

// The Wtheta mixing ratio (or other) fields of one call, by name
struct Cloud {
  atm::Fld *area, *bulk, *frozen, *liquid;
};

Cloud cloud_fields(Model& model) {
  atm::Store& s = model.atm->store;
  return {&s["area_fraction"], &s["bulk_fraction"], &s["frozen_fraction"], &s["liquid_fraction"]};
}

// level_one_temp_inc_kernel: the land temperatures follow the increment of the lowest air temperature (the second Wtheta level)
void level_one_temp_inc(Model& model, const Field& temperature_inc) {
  namespace jc = lfric::physics::jules_control_init_mod;
  namespace js = lfric::physics::jules_snow_mod;
  atm::Store& store = model.atm->store;
  const auto wth = model.fs(FsKind::Wtheta);
  atm::Fld& soil_temperature = store["soil_temperature"];
  const atm::Fld& tile_fraction = store["tile_fraction"];
  const atm::Fld& snow_depth = store["snow_depth"];
  const atm::Fld& n_snow_layers = store["n_snow_layers"];
  atm::Fld& tile_temperature = store["tile_temperature"];
  atm::Fld& snow_layer_temp = store["snow_layer_temp"];
  const int n_land_tile = jc::n_land_tile, nsmax = js::nsmax;
  const int snow_lev_tile = n_land_tile * nsmax;
  // jules_physics_init has set the layer thicknesses by the initial update (the physics' own call comes later in the port)
  const lfric::NamelistFile nml(model.config_path);
  js::init_snow(nml);
  lfric::physics::jules_surface_types_mod::init_albedo(nml);  // lake
  const int lake = lfric::physics::jules_surface_types_mod::lake;
  if (snow_layer_temp.ndata != snow_lev_tile) throw std::runtime_error("iau: the snow layers per cell differ from the tiles' layers");
  constexpr double rmdi = -32768.0 * 32768.0, snow_response_depth = 0.3, thin_snow_thresh = 0.04, T_freeze_h2o = 273.15;
  const double* inc = P(temperature_inc);
  for (int c = 0; c < store.nowned; ++c) {
    const double t_level1_inc = inc[wth->dofmap_host(c, 0) + 1];
    const std::size_t tile = static_cast<std::size_t>(tile_fraction.fs->dofmap_host(c, 0)) * tile_fraction.ndata;
    const std::size_t depth = static_cast<std::size_t>(snow_depth.fs->dofmap_host(c, 0)) * snow_depth.ndata;
    const std::size_t nlay = static_cast<std::size_t>(n_snow_layers.fs->dofmap_host(c, 0)) * n_snow_layers.ndata;
    const std::size_t ttemp = static_cast<std::size_t>(tile_temperature.fs->dofmap_host(c, 0)) * tile_temperature.ndata;
    const std::size_t soil = static_cast<std::size_t>(soil_temperature.fs->dofmap_host(c, 0)) * soil_temperature.ndata;
    const std::size_t snow = static_cast<std::size_t>(snow_layer_temp.fs->dofmap_host(c, 0)) * snow_layer_temp.ndata;
    double total_land_frac = 0.0;
    std::vector<double> land_tile_frac(n_land_tile), weight_soil_snow(n_land_tile), weight_snow_layer(nsmax);
    std::vector<char> l_update_soil_temperature(n_land_tile, 0), l_update_tile_temperature(n_land_tile, 0), no_snow(n_land_tile, 1),
        valid_tile(n_land_tile, 0), l_update_snow_layer_temp(snow_lev_tile, 0);
    for (int n = 1; n <= n_land_tile; ++n) total_land_frac = total_land_frac + tile_fraction.r[tile + n - 1];
    for (int n = 1; n <= n_land_tile; ++n)
      land_tile_frac[n - 1] = total_land_frac > 0.0 ? tile_fraction.r[tile + n - 1] / total_land_frac : 0.0;
    for (int n = 1; n <= n_land_tile; ++n) {
      if (n_snow_layers.i[nlay + n - 1] > 0) no_snow[n - 1] = 0;
      if (land_tile_frac[n - 1] > 0.0 && n != lake) valid_tile[n - 1] = 1;
      if (valid_tile[n - 1] && tile_temperature.r[ttemp + n - 1] > rmdi) l_update_tile_temperature[n - 1] = 1;
      if (valid_tile[n - 1] && soil_temperature.r[soil] > rmdi) l_update_soil_temperature[n - 1] = 1;
      for (int i = 1; i <= nsmax; ++i) {
        const int i_snow = (n - 1) * nsmax + i - 1;
        if (valid_tile[n - 1] && snow_layer_temp.r[snow + i_snow] > rmdi) l_update_snow_layer_temp[i_snow] = 1;
      }
    }
    for (int n = 1; n <= n_land_tile; ++n)
      weight_soil_snow[n - 1] = std::max(0.0, 1.0 - snow_depth.r[depth + n - 1] / thin_snow_thresh);
    weight_snow_layer[0] = 1.0;
    double z_snow = 0.5 * js::dzsnow[0];
    for (int i = 2; i <= nsmax; ++i) {
      z_snow = z_snow + 0.5 * (js::dzsnow[i - 2] + js::dzsnow[i - 1]);
      weight_snow_layer[i - 1] = (snow_response_depth - z_snow) / (0.5 * snow_response_depth);
      weight_snow_layer[i - 1] = std::min(1.0, weight_snow_layer[i - 1]);
      weight_snow_layer[i - 1] = std::max(0.0, weight_snow_layer[i - 1]);
    }
    for (int n = 1; n <= n_land_tile; ++n) {
      double& tt = tile_temperature.r[ttemp + n - 1];
      double& st = soil_temperature.r[soil];
      if (no_snow[n - 1]) {
        if (l_update_tile_temperature[n - 1]) tt = tt + t_level1_inc;
        if (l_update_soil_temperature[n - 1]) st = st + land_tile_frac[n - 1] * t_level1_inc;
      } else {
        if (l_update_tile_temperature[n - 1] && tt < T_freeze_h2o) tt = std::min(tt + t_level1_inc, T_freeze_h2o);
        if (l_update_soil_temperature[n - 1] && st < T_freeze_h2o)
          st = std::min(st + weight_soil_snow[n - 1] * land_tile_frac[n - 1] * t_level1_inc, T_freeze_h2o);
        for (int i = 1; i <= nsmax; ++i) {
          const int i_snow = (n - 1) * nsmax + i - 1;
          if (l_update_snow_layer_temp[i_snow]) {
            double& sl = snow_layer_temp.r[snow + i_snow];
            sl = std::min(sl + weight_snow_layer[i - 1] * t_level1_inc, T_freeze_h2o);
          }
        }
      }
    }
  }
}

// add_iau_inc, with the total weighted increments in tot
void add_iau_inc(Model& model, const IncSet& tot) {
  const Settings& s = model.settings;
  const Settings::Iau& iau = s.iau;
  const auto wth = model.fs(FsKind::Wtheta);
  const auto w3 = model.fs(FsKind::W3);
  const int nl = model.fs(FsKind::W3)->nlayers();
  const int nc = w3->ncell();
  atm::Store& store = model.atm->store;
  const lfric::NamelistFile nml(model.config_path);
  physics::planet_constants_mod::init(nml);
  physics::pc2_checks_options_mod::init(nml);
  physics::cloud_inputs_mod::init_pc2_homog_g_method(nml);
  const Cloud cl = cloud_fields(model);

  // the earlier state
  const Field theta_earlier = copy_of(model.theta, "theta_earlier");
  const Field mv_earlier = copy_of(model.mr[imr_v], "mv_earlier"), mcl_earlier = copy_of(model.mr[imr_cl], "mcl_earlier"),
              mci_earlier = copy_of(model.mr[imr_ci], "mci_earlier"), mr_earlier = copy_of(model.mr[imr_r], "mr_earlier"),
              ms_earlier = copy_of(model.mr[imr_s], "ms_earlier"), mg_earlier = copy_of(model.mr[imr_g], "mg_earlier");
  (void)mr_earlier;
  (void)mg_earlier;
  const Field& exner_earlier_wth = model.physics->exner_in_wth;
  const Field temperature_earlier(wth, "temperature_earlier");
  builtins::X_times_Y(temperature_earlier, exner_earlier_wth, theta_earlier);

  // theta and exner
  builtins::inc_X_plus_Y(model.theta, tot.theta);
  builtins::inc_X_plus_Y(model.exner, tot.exner);
  const Field exner_wth(wth, "exner_wth");
  sample_w3_to_wtheta(model, exner_wth, model.exner);

  // the wind
  const Field u_inc(model.fs(FsKind::W2), "u_inc");
  const Field upward_wind_tmp(wth, "upward_wind_tmp");
  builtins::setval_c(upward_wind_tmp, 0.0);
  set_wind(model, u_inc, tot.u, tot.v, upward_wind_tmp);
  psy::invoke(phys::set_any_dof_kernel{}, u_inc, 6, 0.0);
  builtins::inc_X_plus_Y(model.u, u_inc);

  // iau_humidity_inc
  const Field q_v(wth, "q_v"), q_cl(wth, "q_cl"), q_ci(wth, "q_ci"), q_r(wth, "q_r"), q_s(wth, "q_s"), q_g(wth, "q_g"),
      one_minus_qs(wth, "one_minus_qs");
  {
    const Field& tm = model.moist_dyn[total_mass];
    builtins::X_divideby_Y(q_v, model.mr[imr_v], tm);
    builtins::X_divideby_Y(q_cl, model.mr[imr_cl], tm);
    builtins::X_divideby_Y(q_ci, model.mr[imr_ci], tm);
    builtins::X_divideby_Y(q_r, model.mr[imr_r], tm);
    builtins::X_divideby_Y(q_s, model.mr[imr_s], tm);
    builtins::X_divideby_Y(q_g, model.mr[imr_g], tm);
    builtins::inc_X_plus_Y(q_v, tot.q);
    builtins::inc_X_plus_Y(q_cl, tot.qcl);
    builtins::inc_X_plus_Y(q_s, tot.qcf);
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      q_limit_test(nl, P(q_v) + b, P(q_cl) + b, P(q_s) + b, cl.area->r.data() + b, cl.bulk->r.data() + b,
                   cl.frozen->r.data() + b, cl.liquid->r.data() + b);
    }
    builtins::setval_c(one_minus_qs, 1.0);
    builtins::inc_X_minus_Y(one_minus_qs, q_v);
    builtins::inc_X_minus_Y(one_minus_qs, q_cl);
    builtins::inc_X_minus_Y(one_minus_qs, q_ci);
    builtins::inc_X_minus_Y(one_minus_qs, q_r);
    builtins::inc_X_minus_Y(one_minus_qs, q_s);
    builtins::inc_X_minus_Y(one_minus_qs, q_g);
    builtins::X_divideby_Y(model.mr[imr_v], q_v, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_cl], q_cl, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_ci], q_ci, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_r], q_r, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_s], q_s, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_g], q_g, one_minus_qs);
  }

  // iau_pc2_assimilation
  if (iau.pc2) {
    Field& m_v = model.mr[imr_v];
    Field& m_cl = model.mr[imr_cl];
    Field& m_ci = model.mr[imr_ci];
    Field& m_s = model.mr[imr_s];
    const Field theta_forcing(wth, "theta_forcing_wth"), mv_forcing(wth, "mv_forcing_wth"), mcl_forcing(wth, "mcl_forcing_wth"),
        ms_forcing(wth, "ms_forcing_wth"), theta_inc(wth, "theta_inc_wth"), mv_inc(wth, "mv_inc_wth"),
        mcl_inc(wth, "mcl_inc_wth"), mci_inc(wth, "mci_inc_wth"), ms_inc(wth, "ms_inc_wth"), cff_inc(wth, "cff_inc_wth"),
        cfl_inc(wth, "cfl_inc_wth"), bcf_inc(wth, "bcf_inc_wth");
    for (const Field* f : {&theta_inc, &mv_inc, &mcl_inc, &mci_inc, &ms_inc, &cff_inc, &cfl_inc, &bcf_inc})
      builtins::setval_c(*f, 0.0);
    // the cloud fractions as fields of the model's space
    const Field cfl(wth, "cfl"), cff(wth, "cff"), bcf(wth, "bcf"), acf(wth, "acf");
    atm::export_field(*cl.liquid, cfl, store.ncells);
    atm::export_field(*cl.frozen, cff, store.ncells);
    atm::export_field(*cl.bulk, bcf, store.ncells);
    atm::export_field(*cl.area, acf, store.ncells);
    builtins::X_minus_Y(theta_forcing, model.theta, theta_earlier);
    builtins::X_minus_Y(mv_forcing, m_v, mv_earlier);
    builtins::X_minus_Y(mcl_forcing, m_cl, mcl_earlier);
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      pc2_homog_iau(nl, P(mv_earlier) + b, P(mcl_earlier) + b, P(cfl) + b, P(cff) + b, P(bcf) + b, P(theta_earlier) + b,
                    P(exner_wth) + b, P(exner_earlier_wth) + b, P(theta_forcing) + b, P(mv_forcing) + b, P(mcl_forcing) + b,
                    P(theta_inc) + b, P(mv_inc) + b, P(mcl_inc) + b, P(cfl_inc) + b, P(bcf_inc) + b, s.dt);
    }
    builtins::inc_X_plus_Y(m_cl, mcl_inc);
    builtins::inc_X_plus_Y(cfl, cfl_inc);
    builtins::inc_X_plus_Y(bcf, bcf_inc);
    builtins::X_minus_Y(ms_forcing, m_s, ms_earlier);
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      iau_pc2_cff(nl, P(ms_earlier) + b, P(ms_forcing) + b, P(bcf) + b, P(cfl) + b, P(cff) + b);
    }
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0), b3 = w3->dofmap_host(c, 0);
      const int32_t map_wth = b + 1, map_w3 = b3 + 1;
      physics::pc2_checks_code(nl, P(m_v), P(m_cl), P(m_ci), P(m_s), P(cfl), P(cff), P(bcf), P(model.theta), P(exner_wth),
                               P(model.exner), P(theta_inc), P(mv_inc), P(mcl_inc), P(mci_inc), P(ms_inc), P(cfl_inc),
                               P(cff_inc), P(bcf_inc), 2, int32_t(N(m_v)), &map_wth, 1, int32_t(N(model.exner)), &map_w3);
    }
    builtins::inc_X_plus_Y(model.theta, theta_inc);
    builtins::inc_X_plus_Y(m_v, mv_inc);
    builtins::inc_X_plus_Y(m_cl, mcl_inc);
    builtins::inc_X_plus_Y(m_ci, mci_inc);
    builtins::inc_X_plus_Y(m_s, ms_inc);
    builtins::inc_X_plus_Y(cfl, cfl_inc);
    builtins::inc_X_plus_Y(cff, cff_inc);
    builtins::inc_X_plus_Y(bcf, bcf_inc);
    // enforce_lower_bound and enforce_upper_bound: the layers 0 to nlayers - 1 of the column
    const auto lower = [&](const Field& f) {
      double* d = P(f);
      for (int c = 0; c < nc; ++c) {
        const int b = wth->dofmap_host(c, 0);
        for (int k = 0; k < nl; ++k)
          if (d[b + k] < 0.0) d[b + k] = 0.0;
      }
    };
    const auto upper = [&](const Field& f) {
      double* d = P(f);
      for (int c = 0; c < nc; ++c) {
        const int b = wth->dofmap_host(c, 0);
        for (int k = 0; k < nl; ++k)
          if (d[b + k] > 1.0) d[b + k] = 1.0;
      }
    };
    lower(m_v);
    lower(m_cl);
    lower(m_ci);
    lower(m_s);
    lower(cfl);
    lower(cff);
    lower(bcf);
    upper(cfl);
    upper(cff);
    upper(bcf);
    builtins::setval_X(acf, bcf);
    atm::import_field(*cl.liquid, cfl, store.ncells);
    atm::import_field(*cl.frozen, cff, store.ncells);
    atm::import_field(*cl.bulk, bcf, store.ncells);
    atm::import_field(*cl.area, acf, store.ncells);
  }

  // temperature and pressure
  const Field temperature(wth, "temperature"), pressure(wth, "pressure");
  builtins::X_times_Y(temperature, exner_wth, model.theta);
  builtins::X_divideby_Y(pressure, temperature, model.theta);
  {
    const double one_over_kappa = s.cp / s.rd;
    double* p = P(pressure);
    for (std::size_t i = 0; i < N(pressure); ++i) p[i] = physics::frpow(p[i], one_over_kappa);
    for (std::size_t i = 0; i < N(pressure); ++i) p[i] = s.p_zero * p[i];
  }

  // level_one_temp_alg
  if (iau.use_level_one_temp) {
    const Field temperature_inc(wth, "temperature_inc");
    builtins::X_minus_Y(temperature_inc, temperature, temperature_earlier);
    level_one_temp_inc(model, temperature_inc);
  }

  // locate_tropopause_alg
  std::vector<int32_t> trop_level(nc, 0);
  for (int c = 0; c < nc; ++c) {
    const int32_t map_wth = wth->dofmap_host(c, 0) + 1, map_2d = c + 1;
    physics::locate_tropopause_code(nl, P(model.theta), P(exner_wth), P(model.height_wth), trop_level.data(), 2,
                                    int32_t(N(model.theta)), &map_wth, 1, nc, &map_2d);
  }

  // iau_humidity_checks
  {
    double* mv = P(model.mr[imr_v]);
    const double* mv_saved = P(mv_earlier);
    const double* t = P(temperature);
    const double* p = P(pressure);
    double* mcl = P(model.mr[imr_cl]);
    double* mci = P(model.mr[imr_ci]);
    double* mrr = P(model.mr[imr_r]);
    double* ms = P(model.mr[imr_s]);
    double* mg = P(model.mr[imr_g]);
    double* cfl = cl.liquid->r.data();
    double* cff = cl.frozen->r.data();
    double* acf = cl.area->r.data();
    double* bcf = cl.bulk->r.data();
    // saturation_limit_kernel
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      for (int k = 0; k <= nl; ++k) {
        double msat;
        physics::qsat_wat_mix(&msat, t + b + k, p + b + k, 1);
        if (mv[b + k] > msat) mv[b + k] = msat;
      }
    }
    // tropopause_limits_kernel
    constexpr double trop_min_rh = 0.01;
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      const int i_trop = trop_level[c];
      for (int k = 0; k <= nl; ++k) {
        if (k <= i_trop) {
          double msat_out;
          physics::qsat_mix(&msat_out, t + b + k, p + b + k, 1);
          mv[b + k] = physics::fmax2(mv[b + k], msat_out * trop_min_rh);
        } else {
          mv[b + k] = mv_saved[b + k];
          mcl[b + k] = 0.0;
          mci[b + k] = 0.0;
          mrr[b + k] = 0.0;
          ms[b + k] = 0.0;
          mg[b + k] = 0.0;
          cfl[b + k] = 0.0;
          cff[b + k] = 0.0;
          acf[b + k] = 0.0;
          bcf[b + k] = 0.0;
        }
      }
    }
  }

  // dry_rho: the wet density increment (times r^2) to the dry density, or the dry density increment
  if (!iau.wet_density) {
    builtins::inc_X_plus_Y(model.rho, tot.rho);
  } else {
    const Field radius_w3(w3, "radius_w3"), wetrho_inc(w3, "wetrho_inc"), rho_inc(w3, "rho_inc");
    double* r = P(radius_w3);
    const double* h = P(model.height_w3);
    for (std::size_t i = 0; i < N(radius_w3); ++i) r[i] = s.planet_radius + h[i];
    builtins::X_divideby_Y(wetrho_inc, tot.rho, radius_w3);
    builtins::inc_X_divideby_Y(wetrho_inc, radius_w3);
    // X_times_Y(rho_inc, wetrho_inc, one_minus_qs) in the Fortran runs over the dofs of rho_inc (W3) and reads
    // one_minus_qs (Wtheta) at the same index: the layouts differ (UPSTREAM_ISSUES N28)
    double* ri = P(rho_inc);
    const double* wr = P(wetrho_inc);
    const double* oq = P(one_minus_qs);
    for (std::size_t i = 0; i < N(rho_inc); ++i) ri[i] = wr[i] * oq[i];
    builtins::inc_X_plus_Y(model.rho, rho_inc);
  }

  model.theta.set_dirty();
  model.exner.set_dirty();
  model.rho.set_dirty();
  for (const Field& m : model.mr) m.set_dirty();
}

// update_iau_alg and calc_total_inc_alg: the increments of the collections that are active, weighted and added
void update_iau(Model& model, const int timestep, const bool ainc_active, const bool addinf_active, const bool bcorr_active,
                const bool pertinc_active) {
  const Settings::Iau& iau = model.settings.iau;
  IauState& st = *model.iau;
  log_event("IAU: calling iau on timestep " + [&] {
    std::string n = std::to_string(timestep);
    return std::string(n.size() < 10 ? 10 - n.size() : 0, ' ') + n;
  }());
  if (ainc_active) {
    log_event("- Minmax and mean/rms IAU increment fields -");
    print_minmax_iau(st.ainc, iau.wet_density);
  }

  // calc_total_inc_alg
  const auto wth = model.fs(FsKind::Wtheta);
  const auto w3 = model.fs(FsKind::W3);
  IncSet tot;
  tot.u = Field(w3, "u_in_w3_tot_inc");
  tot.v = Field(w3, "v_in_w3_tot_inc");
  tot.q = Field(wth, "q_tot_inc");
  tot.qcl = Field(wth, "qcl_tot_inc");
  tot.qcf = Field(wth, "qcf_tot_inc");
  tot.theta = Field(wth, "theta_tot_inc");
  tot.exner = Field(w3, "exner_tot_inc");
  tot.rho = Field(w3, iau.wet_density ? "rho_r2_tot_inc" : "rho_tot_inc");
  for (const Field* f : {&tot.u, &tot.v, &tot.q, &tot.qcl, &tot.qcf, &tot.theta, &tot.exner, &tot.rho}) builtins::setval_c(*f, 0.0);
  // update_total_inc: inc_X_plus_bY of every field
  const auto update_total_inc = [&](const double weight, const IncSet& inc) {
    const auto add = [&](const Field& total, const Field& d) {
      double* t = P(total);
      const double* x = P(d);
      for (std::size_t i = 0; i < N(total); ++i) t[i] = t[i] + weight * x[i];
    };
    add(tot.u, inc.u);
    add(tot.v, inc.v);
    add(tot.q, inc.q);
    add(tot.qcl, inc.qcl);
    add(tot.qcf, inc.qcf);
    add(tot.theta, inc.theta);
    add(tot.exner, inc.exner);
    add(tot.rho, inc.rho);
  };
  const auto active = [&](const bool tendency, const bool use_mixed_weight, const char* what, const IncSet& inc) {
    if (!inc.alive) throw std::runtime_error(std::string("iau: the ") + what + " increments were removed before their step");
    const double weight = use_mixed_weight ? 1.0 : iau_weight(model, tendency);
    log_event(std::string("IAU: weight used for ") + what + " = " + fortran_f(weight, 16, 8));
    update_total_inc(weight, inc);
  };
  if (ainc_active) active(iau.tendency_ainc, iau.mode == "time_mixed", "analysis increments", st.ainc);
  if (addinf_active) active(iau.tendency_addinf, false, "additive inflation", st.addinf);
  if (bcorr_active) active(iau.tendency_bcorr, false, "bias correction", st.bcorr);
  if (pertinc_active) active(iau.tendency_pertinc, false, "pert inc", st.pert);

  add_iau_inc(model, tot);

  moist_dyn_factors(model);
  map_physics_fields(model);
}

// A surface-increment variable (ndata values, then the cells) of a file into a field of ndata values per cell
atm::Fld read_surf_variable(Model& model, const std::string& path, const std::string& variable, const std::string& name, const int ndata) {
  atm::Store& store = model.atm->store;
  atm::Fld f = store.create_2d(name, ndata);
  store.erase(name);
  const anc::Variable v = anc::read_variable(path, variable);
  const Mesh& mesh = f.fs->mesh();
  const std::size_t nface = static_cast<std::size_t>(mesh.local_mesh().ncells_global);
  if ((ndata > 1 && (v.dims.size() != 2 || v.dims[0] != static_cast<std::size_t>(ndata))) || (ndata == 1 && v.dims.size() != 1) ||
      v.dims.back() != nface)
    throw std::runtime_error("iau file: " + variable + " is not (" + std::to_string(ndata) + " values, " + std::to_string(nface) + " cells)");
  for (int cell = 0; cell < mesh.ncells_2d(); ++cell) {
    const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(cell));
    const std::size_t base = static_cast<std::size_t>(f.fs->dofmap_host(cell, 0)) * static_cast<std::size_t>(ndata);
    for (int k = 0; k < ndata; ++k) f.r[base + static_cast<std::size_t>(k)] = v.values[static_cast<std::size_t>(k) * nface + gid];
  }
  return f;
}

// The same through XIOS: read_field_generic of the field `id` of the file iau_surf or iau_sst into the owned cells
atm::Fld read_surf_xios(Model& model, const std::string& id, const int ndata) {
  atm::Store& store = model.atm->store;
  atm::Fld f = store.create_2d(id, ndata);
  store.erase(id);
  const int nowned = store.nowned;
  std::vector<double> v(static_cast<std::size_t>(nowned) * static_cast<std::size_t>(ndata));
  model.output->read_columns(id, v.data(), ndata, nowned);
  for (int cell = 0; cell < nowned; ++cell) {
    const std::size_t base = static_cast<std::size_t>(f.fs->dofmap_host(cell, 0)) * static_cast<std::size_t>(ndata);
    for (int k = 0; k < ndata; ++k) f.r[base + static_cast<std::size_t>(k)] = v[static_cast<std::size_t>(cell) * static_cast<std::size_t>(ndata) + static_cast<std::size_t>(k)];
  }
  return f;
}

void dump_surf(const std::string& name, const atm::Fld& f, const int nowned) {
  if (!std::getenv("LFRIC_READ_DUMP")) return;
  std::vector<double> v;
  for (int cell = 0; cell < nowned; ++cell) {
    const std::size_t base = static_cast<std::size_t>(f.fs->dofmap_host(cell, 0)) * static_cast<std::size_t>(f.ndata);
    for (int k = 0; k < f.ndata; ++k) v.push_back(f.r[base + static_cast<std::size_t>(k)]);
  }
  lfric::io::dump_read_values("iau_surf", name, v.data(), v.size());
}

// log_field_minmax of a field of several values per cell, at INFO
void log_minmax(const std::string& label, const atm::Fld& f, const int nowned) {
  double lo = 0.0, hi = 0.0;
  bool first = true;
  for (int c = 0; c < nowned; ++c) {
    const std::size_t base = static_cast<std::size_t>(f.fs->dofmap_host(c, 0)) * static_cast<std::size_t>(f.ndata);
    for (int k = 0; k < f.ndata; ++k) {
      const double x = f.r[base + static_cast<std::size_t>(k)];
      if (first || x < lo) lo = x;
      if (first || x > hi) hi = x;
      first = false;
    }
  }
  log_event("Min/max " + label + " = " + fortran_e(parallel::global_min(lo), 16, 8) + fortran_e(parallel::global_max(hi), 16, 8));
}

// add_surf_inc_alg: surf_inc_update_kernel and limit_soil_moist_kernel, with the grid-box snow mass (weighted_ave_kernel)
void add_surf_inc(Model& model, IauState& st) {
  namespace jc = lfric::physics::jules_control_init_mod;
  namespace js = lfric::physics::jules_snow_mod;
  atm::Store& store = model.atm->store;
  log_event("- Minmax IAU surface increment fields -");
  log_minmax("soil_moisture_inc", st.soil_moisture, store.nowned);
  log_minmax("soil_temperature_inc", st.soil_temperature, store.nowned);
  log_minmax("tile_temperature_inc", st.tile_temperature, store.nowned);
  log_minmax("snow_layer_temp_inc", st.snow_layer_temp, store.nowned);
  const atm::Fld& soil_moist_wilt = store["soil_moist_wilt"];
  const atm::Fld& soil_moist_sat = store["soil_moist_sat"];
  atm::Fld& soil_temperature = store["soil_temperature"];
  atm::Fld& soil_moisture = store["soil_moisture"];
  atm::Fld& snow_layer_temp = store["snow_layer_temp"];
  atm::Fld& tile_temperature = store["tile_temperature"];
  const atm::Fld& tile_snow_mass = store["tile_snow_mass"];
  const atm::Fld& tile_fraction = store["tile_fraction"];
  const int n_land_tile = jc::n_land_tile, nsmax = js::nsmax, sm_levels = soil_temperature.ndata;
  const auto base = [](const atm::Fld& f, const int c) { return static_cast<std::size_t>(f.fs->dofmap_host(c, 0)) * static_cast<std::size_t>(f.ndata); };
  const int snow_lev_tile = n_land_tile * nsmax;
  if (snow_layer_temp.ndata != snow_lev_tile || st.snow_layer_temp.ndata != snow_lev_tile)
    throw std::runtime_error("iau: the snow layers per cell differ from the tiles' layers");
  constexpr double um_rmdi = -1073741824.0, T_freeze_h2o = 273.15, density_h2o = 1000.0;
  for (int c = 0; c < store.nowned; ++c) {
    // weighted_ave_code
    double grid_snow_mass = 0.0;
    {
      const std::size_t t = base(tile_snow_mass, c), w = base(tile_fraction, c);
      double total_weight = 0.0;
      for (int i = 0; i < n_land_tile; ++i) total_weight = total_weight + tile_fraction.r[w + i];
      for (int i = 0; i < n_land_tile; ++i)
        if (tile_fraction.r[w + i] > 0.0) grid_snow_mass = grid_snow_mass + tile_snow_mass.r[t + i] * tile_fraction.r[w + i] / total_weight;
    }
    // surf_inc_update_code
    const std::size_t soil = base(soil_temperature, c), ti = base(st.tile_temperature, c), tt = base(tile_temperature, c),
                      sn = base(snow_layer_temp, c), sat = base(soil_moist_sat, c);
    std::vector<char> l_soil_t(sm_levels, 0), l_soil_m(sm_levels, 0), l_tile(n_land_tile, 0), l_snow(snow_lev_tile, 0);
    if (soil_moist_sat.r[sat] > 0.0) {
      for (int n = 0; n < nsmax; ++n) {  // as above: the kernel's sm_levels is nsmax
        if (st.soil_temperature.r[soil + n] > um_rmdi) l_soil_t[n] = 1;
        if (st.soil_moisture.r[soil + n] > um_rmdi && grid_snow_mass <= 0.05) l_soil_m[n] = 1;
      }
    }
    for (int n = 0; n < n_land_tile; ++n)
      if (st.tile_temperature.r[ti + n] > um_rmdi && tile_temperature.r[tt + n] > um_rmdi) l_tile[n] = 1;
    if (nsmax > 0)
      for (int n = 0; n < snow_lev_tile; ++n)
        if (st.snow_layer_temp.r[sn + n] > um_rmdi && snow_layer_temp.r[sn + n] > um_rmdi) l_snow[n] = 1;
    for (int n = 0; n < nsmax; ++n) {  // the kernel's sm_levels is nsmax (UPSTREAM_ISSUES N34)
      if (l_soil_t[n]) soil_temperature.r[soil + n] = soil_temperature.r[soil + n] + st.soil_temperature.r[soil + n];
      if (l_soil_m[n]) soil_moisture.r[soil + n] = soil_moisture.r[soil + n] + st.soil_moisture.r[soil + n];
    }
    for (int n = 0; n < n_land_tile; ++n)
      if (l_tile[n]) tile_temperature.r[tt + n] = tile_temperature.r[tt + n] + st.tile_temperature.r[ti + n];
    if (nsmax > 0)
      for (int n = 0; n < snow_lev_tile; ++n)
        if (l_snow[n]) {
          snow_layer_temp.r[sn + n] = snow_layer_temp.r[sn + n] + st.snow_layer_temp.r[sn + n];
          snow_layer_temp.r[sn + n] = std::min(snow_layer_temp.r[sn + n], T_freeze_h2o);
        }
    // limit_soil_moist_code
    if (soil_moist_sat.r[sat] > 0.0) {
      const std::size_t wilt = base(soil_moist_wilt, c);
      for (int n = 0; n < sm_levels; ++n) {
        const double dz = lfric::physics::jules_soil_mod::dzsoil[n];
        const double smc_min = 0.1 * soil_moist_wilt.r[wilt] * dz * density_h2o;
        const double smc_max = soil_moist_sat.r[sat] * dz * density_h2o;
        if (soil_moisture.r[soil + n] < smc_min) soil_moisture.r[soil + n] = smc_min;
        else if (soil_moisture.r[soil + n] > smc_max) soil_moisture.r[soil + n] = smc_max;
      }
    }
  }
}

// update_iau_sst_alg: the sea surface temperature increment added to the sea tile's temperature (multi_insert_kernel)
void update_iau_sst(Model& model, IauState& st) {
  namespace jc = lfric::physics::jules_control_init_mod;
  atm::Store& store = model.atm->store;
  atm::Fld& tile_temperature = store["tile_temperature"];
  for (int c = 0; c < store.nowned; ++c) {
    const std::size_t tt = static_cast<std::size_t>(tile_temperature.fs->dofmap_host(c, 0)) * tile_temperature.ndata;
    const std::size_t ts = static_cast<std::size_t>(st.tstar_sea.fs->dofmap_host(c, 0)) * st.tstar_sea.ndata;
    for (int i = 0; i < jc::n_sea_tile; ++i) {
      double& sea = tile_temperature.r[tt + jc::first_sea_tile - 1 + i];
      sea = sea + st.tstar_sea.r[ts + i];
    }
  }
}

}  // namespace

void iau_initialise(Model& model) {
  const Settings& s = model.settings;
  if (!s.iau.on) return;
  if (!model.atm || !model.physics) throw std::runtime_error("iau: the increments need the UM physics (section_choice iau)");
  auto st = std::make_shared<IauState>();
  const Settings::Iau& iau = s.iau;
  log_event("Create IAU fields");
  st->ainc = make_set(model, "", "_inc");
  if (iau.use_pertinc) {
    log_event("Create IAU pert fields");
    st->pert = make_set(model, "", "_pert_inc");
  }
  if (iau.surf) log_event("Create IAU land surface fields");
  if (iau.sst) log_event("Create IAU sst fields");
  if (iau.use_addinf) {
    log_event("Create IAU additive inflation fields");
    st->addinf = make_set(model, "", "_inc");
  }
  if (iau.use_bcorr) {
    log_event("Create IAU bias correction fields");
    st->bcorr = make_set(model, "", "_inc");
  }
  log_event("Create IAU total weighted increment fields");
  const bool xios = !read_with_netcdf();
  if (xios && !model.output) throw std::runtime_error("iau: reading the increments needs XIOS (use_xios_io)");
  // init_multifile_io: the first files of the additive inflation and the bias correction (iau_incs_firstfile_io: each in a
  // context named after the file)
  const auto basename = [](const std::string& p) { const auto k = p.rfind('/'); return k == std::string::npos ? p : p.substr(k + 1); };
  const int step0 = model.config.time.timestep_start;  // (the model clock's step at initialisation: its first step)
  if (iau.use_addinf) {
    if (xios) read_set_context(model, st->addinf, basename(iau.addinf_path), "iau_addinf_fields", iau.addinf_path, step0);
    else read_set(st->addinf, iau.addinf_path + ".nc", field_names(iau.wet_density), false);
    dump_set("iau_addinf", st->addinf);
  }
  if (iau.use_bcorr) {
    if (xios) read_set_context(model, st->bcorr, basename(iau.bcorr_path), "iau_bcorr_fields", iau.bcorr_path, step0);
    else read_set(st->bcorr, iau.bcorr_path + ".nc", field_names(iau.wet_density), false);
    dump_set("iau_bcorr", st->bcorr);
  }
  // initialise_model_data
  log_event("IAU: read file in initialise");
  if (xios) read_set_xios(model, st->ainc, true);
  else read_set(st->ainc, iau.path + ".nc", file_names(iau.wet_density), true);
  dump_set("iau", st->ainc);
  if (iau.use_pertinc) {
    log_event("IAU: read pertinc file in initialise");
    if (xios) read_set_xios(model, st->pert, true);
    else read_set(st->pert, iau.pert_path + ".nc", field_names(iau.wet_density), true);
    dump_set("iau_pert", st->pert);
  }
  atm::Store& store = model.atm->store;
  namespace jc = lfric::physics::jules_control_init_mod;
  if (iau.surf) {
    log_event("IAU: read surf inc file in initialise");
    const std::string path = iau.surf_path + ".nc";
    const int nsoil = store["soil_temperature"].ndata, nsnow = store["snow_layer_temp"].ndata;
    // (read_state of iau_surf_fields: the collection's order)
    if (xios) {
      st->soil_temperature = read_surf_xios(model, "soil_temperature_inc", nsoil);
      st->soil_moisture = read_surf_xios(model, "soil_moisture_inc", nsoil);
      st->snow_layer_temp = read_surf_xios(model, "snow_layer_temp_inc", nsnow);
      st->tile_temperature = read_surf_xios(model, "tile_temperature_inc", jc::n_land_tile);
    } else {
      st->soil_temperature = read_surf_variable(model, path, "soil_temperature", "soil_temperature_inc", nsoil);
      st->soil_moisture = read_surf_variable(model, path, "soil_moisture", "soil_moisture_inc", nsoil);
      st->snow_layer_temp = read_surf_variable(model, path, "tile_snow_layer_temp", "snow_layer_temp_inc", nsnow);
      st->tile_temperature = read_surf_variable(model, path, "tile_temperature", "tile_temperature_inc", jc::n_land_tile);
    }
    dump_surf("soil_temperature_inc", st->soil_temperature, store.nowned);
    dump_surf("soil_moisture_inc", st->soil_moisture, store.nowned);
    dump_surf("snow_layer_temp_inc", st->snow_layer_temp, store.nowned);
    dump_surf("tile_temperature_inc", st->tile_temperature, store.nowned);
    st->surf_alive = true;
  }
  if (iau.sst) {
    log_event("IAU: read sst inc file in initialise");
    if (xios) st->tstar_sea = read_surf_xios(model, "tstar_sea_inc", 1);
    else st->tstar_sea = read_surf_variable(model, iau.sst_path + ".nc", "tstar", "tstar_sea_inc", 1);
    dump_surf("tstar_sea_inc", st->tstar_sea, store.nowned);
    st->sst_alive = true;
  }
  model.iau = st;
}

void iau_initial_update(Model& model) {
  const Settings& s = model.settings;
  if (!s.iau.on || !model.iau) return;
  IauState& st = *model.iau;
  // gungho_driver's initialise: the analysis increments of the modes 'instantaneous' and 'time_mixed' are added to the initial state
  // (the weight 1 of the instantaneous mode, or of time_mixed), then the land-surface and SST increments; each collection is then removed
  if (s.iau.mode == "instantaneous" || s.iau.mode == "time_mixed") {
    update_iau(model, model.config.time.timestep_start, true, false, false, false);
    st.ainc = IncSet{};  // remove_field_collection("iau_fields")
  }
  if (s.iau.surf) {
    add_surf_inc(model, st);
    st.surf_alive = false;
  }
  if (s.iau.sst) {
    update_iau_sst(model, st);
    st.sst_alive = false;
  }
}

void iau_step(Model& model, int timestep) {
  const Settings& s = model.settings;
  const Settings::Iau& iau = s.iau;
  if (!iau.on || !model.iau) return;
  IauState& st = *model.iau;
  // setup_step_multifile_io: the contexts that start at this step read their files into the collections (the additive inflation,
  // analysis increments and bias correction, in this order); a file's increments take the place of the earlier file's
  // (through XIOS: each file in its context, "multifile_context_<name>", made at the step it starts on: the model clock's step
  // is then timestep, and the context reads its file as its definition closes)
  const auto multifile = [&](const std::vector<Settings::Iau::File>& files, IncSet& set, const char* what, const char* xios_id) {
    for (const Settings::Iau::File& f : files) {
      if (timestep != iau_ts_num(model, f.start_time)) continue;
      if (!set.alive) throw std::runtime_error(std::string("iau: a file of the ") + what + " increments starts after the collection was removed");
      if (!read_with_netcdf()) read_set_context(model, set, f.name, xios_id, f.filename, timestep);
      else read_set(set, f.filename + ".nc", field_names(iau.wet_density), false);
      dump_set(xios_id, set);
    }
  };
  if (iau.use_addinf) multifile(iau.addinf_io, st.addinf, "additive inflation", "iau_addinf_fields");
  if (iau.ainc_multifile) multifile(iau.ainc_io, st.ainc, "analysis", "iau_fields");
  if (iau.use_bcorr) multifile(iau.bcorr_io, st.bcorr, "bias correction", "iau_bcorr_fields");

  // iau_main_alg
  bool ainc_active = false, addinf_active = false, bcorr_active = false, pertinc_active = false;
  const int ts_end = iau_ts_end(model);
  if (iau.mode == "time_window") {
    if (timestep >= iau.ts_start && timestep <= ts_end) {
      ainc_active = true;
      if (iau.use_pertinc) pertinc_active = true;
    } else if (timestep > ts_end) {
      st.ainc = IncSet{};
      if (iau.use_pertinc) st.pert = IncSet{};
    }
  } else if (iau.mode == "time_mixed" && iau.use_pertinc) {
    if (timestep >= iau.ts_start && timestep <= ts_end) {
      pertinc_active = true;
    } else if (timestep > ts_end) {
      st.pert = IncSet{};
    }
  }
  if (iau.use_addinf) addinf_active = true;
  if (iau.use_bcorr) bcorr_active = true;
  if (ainc_active || addinf_active || bcorr_active || pertinc_active)
    update_iau(model, timestep, ainc_active, addinf_active, bcorr_active, pertinc_active);
}

}  // namespace gungho_model
