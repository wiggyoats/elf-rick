// Initialisation from a start dump: see start_dump.hpp.
#include "apps/gungho_model/start_dump.hpp"

#include <netcdf.h>

#include <cmath>
#include <fstream>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "apps/gungho_model/chemistry_fields.hpp"
#include "apps/gungho_model/column_physics.hpp"
#include "apps/gungho_model/gungho_model_kernels.hpp"
#include "apps/gungho_model/semi_implicit_kernels.hpp"
#include "apps/gungho_model/si_operators_kernels.hpp"
#include "apps/gungho_model/start_dump_kernels.hpp"
#include "infrastructure/log.hpp"
#include "io/output.hpp"
#include "infrastructure/psy.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/mass_matrix_solver.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

void check(const int status, const std::string& what) {
  if (status != NC_NOERR) throw std::runtime_error("start dump: NetCDF error (" + what + "): " + nc_strerror(status));
}

// A variable of the dump, its dimensions (levels, cells) or (cells).
struct DumpVariable {
  std::vector<std::size_t> dims;
  std::vector<double> values;
};

DumpVariable read_variable(const std::string& path, const std::string& variable) {
  int ncid = 0, varid = 0, ndims = 0;
  check(nc_open(path.c_str(), NC_NOWRITE, &ncid), "open " + path);
  check(nc_inq_varid(ncid, variable.c_str(), &varid), "variable " + variable);
  check(nc_inq_varndims(ncid, varid, &ndims), variable);
  int dimids[NC_MAX_VAR_DIMS];
  check(nc_inq_vardimid(ncid, varid, dimids), variable);
  DumpVariable v;
  std::size_t n = 1;
  for (int d = 0; d < ndims; ++d) {
    std::size_t len = 0;
    check(nc_inq_dimlen(ncid, dimids[d], &len), variable);
    v.dims.push_back(len);
    n *= len;
  }
  v.values.resize(n);
  check(nc_get_var_double(ncid, varid, v.values.data()), variable);
  check(nc_close(ncid), "close");
  return v;
}

const std::string& dump_path(const Model& model) {
  if (!model.settings.start_dump.on) throw std::runtime_error("start dump: not requested");
  return model.settings.start_dump.path;
}

// Gets a dump field's value for a (level, global cell).
Field filled_field(const std::string& path, const std::string& variable, const std::shared_ptr<const FunctionSpace>& fs) {
  const DumpVariable v = read_variable(path, variable);
  const Mesh& mesh = fs->mesh();
  const std::size_t nface = static_cast<std::size_t>(mesh.local_mesh().ncells_global);
  const int nlayers = mesh.nlayers();
  const bool twod = v.dims.size() == 1;
  if (v.dims.back() != nface)
    throw std::runtime_error("start dump: " + variable + " has " + std::to_string(v.dims.back()) + " cells, the mesh " +
                             std::to_string(nface));
  int nlev = 1;
  if (twod) {
    if (nlayers != 1 || fs->ndata() != 1) throw std::runtime_error("start dump: " + variable + " is 2D, its space is not");
  } else {
    nlev = static_cast<int>(v.dims[0]);
    const int expected = fs->kind() == FsKind::Wtheta ? nlayers + 1 : nlayers;
    if ((fs->kind() != FsKind::W3 && fs->kind() != FsKind::Wtheta) || nlev != expected || fs->ndata() != 1)
      throw std::runtime_error("start dump: " + variable + " has " + std::to_string(nlev) + " levels, the space needs " +
                               std::to_string(expected));
  }
  Field f(fs, variable);
  Kokkos::View<r_def*, Kokkos::HostSpace> h("dump", f.data().extent(0));
  Kokkos::deep_copy(h, 0.0);
  for (int cell = 0; cell < mesh.ncells_2d(); ++cell) {
    const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(cell));
    const int base = fs->dofmap_host(cell, 0);
    for (int k = 0; k < nlev; ++k) h(base + k) = v.values[static_cast<std::size_t>(k) * nface + gid];
  }
  Kokkos::deep_copy(f.data(), h);
  f.set_dirty();
  return f;
}

// The model's Wtheta zero field (upward_wind_in_wtheta: set to zero after it is read).
Field zero_field(Model& model, FsKind kind, const char* name) {
  Field f(model.fs(kind), name);
  builtins::setval_c(f, 0.0);
  return f;
}

// get_nearest_level: the (one-based) level whose eta is nearest 0.01 * height.
int nearest_level(const Mesh& mesh, const int height) {
  const std::vector<r_def>& eta = mesh.eta();
  int best = 0;
  r_def best_abs = std::abs(eta[0] - 0.01 * height);
  for (std::size_t i = 1; i < eta.size(); ++i) {
    const r_def a = std::abs(eta[i] - 0.01 * height);
    if (a < best_abs) {
      best_abs = a;
      best = static_cast<int>(i);
    }
  }
  return best + 1;
}

}  // namespace

// hydrostatic_balance of map_fd_to_prognostics_alg_mod: with exner_from_rho, the Exner pressure from the equation of state at
// the level eos_height names; then hydrostatic balance with the vertical Coriolis term from there (and, with recompute_rho, the
// density from the equation of state), in the columns the mask (W3, null for every column) is on.
void hydrostatic_balance(Model& model, const Field& exner, const Field& rho, const Field& theta, const Field& u,
                         const std::array<Field, num_moist_factors>& moist_dyn, const int eos_height, const bool recompute_rho,
                         const bool exner_from_rho, const Field* lbc_mask) {
  const Settings& s = model.settings;
  if (!s.shallow) throw std::runtime_error("gungho_model port: the hydrostatic balance is ported for shallow atmospheres only");
  const Coordinates& c = model.coordinates;
  const Field& phi = get_geopotential(model);
  const bool planar = !model.u.fs().mesh().is_spherical();

  // vert_coriolis: get_vert_coriolis (lowest order, always built)
  const Operator vert_coriolis(model.fs(FsKind::Wtheta), model.fs(FsKind::W2), "vert_coriolis");
  ops::check_coordinates(c);
  psy::invoke(dumpk::compute_vert_coriolis_matrix_kernel{c.transform, planar}, vert_coriolis, c.chi, c.panel_id,
              s.gw.scaled_omega, s.f_lat, model.constants->quadrature());

  // c_vert_term = M_theta^-1 (vert_coriolis u), with the boundary conditions
  const Field c_vert_term(model.fs(FsKind::Wtheta), "c_vert_term"), r_c(model.fs(FsKind::Wtheta), "r_c");
  builtins::setval_c(c_vert_term, 0.0);
  builtins::setval_c(r_c, 0.0);
  psy::invoke(sik::dg_inc_matrix_vector_kernel<r_def>{}, r_c, u, vert_coriolis);
  ops::enforce_bc(r_c);
  mass_matrix_solver_alg(*model.constants, s.solver, c_vert_term, r_c, true);
  ops::enforce_bc(c_vert_term);

  int eos_level = nearest_level(*model.meshes.prime, eos_height);
  if (eos_level == model.meshes.prime->nlayers() + 1) eos_level = eos_level - 1;

  if (exner_from_rho) {
    // sample_eos_pressure at level eos_level - 1 (the kernel's levels start at zero)
    const int eos_lev_m1 = eos_level - 1;
    psy::invoke(sik::sample_eos_pressure_kernel{s.rd, s.p_zero, s.kappa}, exner, rho, theta, moist_dyn[gas_law], eos_lev_m1,
                eos_lev_m1);
  }

  Field ones;
  if (lbc_mask == nullptr) {
    ones = Field(exner.fs_ptr(), "mask");
    builtins::setval_c(ones, 1.0);
    lbc_mask = &ones;
  }
  psy::invoke(dumpk::hydrostatic_coriolis_kernel{}, exner, theta, c_vert_term, moist_dyn, phi, model.height_w3, *lbc_mask, s.cp,
              eos_level);
  if (recompute_rho)
    psy::invoke(init::sample_eos_rho_kernel{}, rho, exner, theta, moist_dyn[gas_law], *lbc_mask, s.kappa, s.rd, s.p_zero);
}

Field read_start_dump_field(const Model& model, const std::string& path, const std::string& id, const std::string& variable,
                            const std::shared_ptr<const FunctionSpace>& fs) {
  if (read_with_netcdf()) {
    Field f = filled_field(path, variable, fs);
    io::dump_read_field("start_dump", id, f);
    return f;
  }
  if (!model.output) throw std::runtime_error("start dump: reading " + id + " needs XIOS (use_xios_io)");
  Field f(fs, variable);
  model.output->read_field(id, f);
  io::dump_read_field("start_dump", id, f);
  return f;
}

Field read_start_dump_field(const Model& model, const std::string& id, const std::string& variable,
                            const std::shared_ptr<const FunctionSpace>& fs) {
  return read_start_dump_field(model, dump_path(model), id, variable, fs);
}

namespace {
// The file the chemistry tracers are read from: the case's iodef.xml (next to the configuration) puts them in the file
// 'read_chem_start' when they are not in the dump; its name is the path without '.nc'. Else the dump (the suite's iodef
// has them in the dump's own field group).
std::string chemistry_file(const std::string& config_path, const std::string& dump) {
  const auto slash = config_path.find_last_of('/');
  const std::string dir = slash == std::string::npos ? "" : config_path.substr(0, slash + 1);
  std::ifstream in(dir + "iodef.xml");
  if (!in) return dump;
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  static const std::regex file_re(R"re(<file\b([^>]*)>)re");
  static const std::regex id_re(R"re(\bid="read_chem_start")re");
  static const std::regex name_re(R"re(\bname="([^"]+)")re");
  for (std::sregex_iterator it(text.begin(), text.end(), file_re), end; it != end; ++it) {
    const std::string attrs = (*it)[1];
    std::smatch m;
    if (std::regex_search(attrs, id_re) && std::regex_search(attrs, m, name_re)) return dir + m[1].str() + ".nc";
  }
  return dump;
}
}  // namespace

// create_fd_prognostics_mod's chemistry fields (chem_scheme strattrop): read in place over init_chemistry_fields_alg's values.
void start_dump_chemistry_fields(const Model& model, atm::Store& store, const std::string& config_path) {
  const std::string path = chemistry_file(config_path, dump_path(model));
  log_event("Reading the StratTrop chemistry tracers from " + path, LogLevel::Debug);
  for (const std::string& name : strattrop_dump_tracers()) {
    atm::Fld& f = store[name];
    if (f.empty || !f.fs) throw std::runtime_error("start dump: the chemistry field " + name + " is not allocated");
    atm::import_field(f, read_start_dump_field(model, path, "read_" + name, name, f.fs), store.ncells);
  }
}

void start_dump_prognostics(Model& model) {
  const Settings& s = model.settings;
  const auto w3 = model.fs(FsKind::W3), wt = model.fs(FsKind::Wtheta);
  log_event("Physics: Creating Finite Difference prognostics...");
  log_event("Physics: Finite diff prognostics created");
  const Field ew_wind = read_start_dump_field(model, "read_ew_wind_in_w3", "ew_wind", w3);
  const Field ns_wind = read_start_dump_field(model, "read_ns_wind_in_w3", "ns_wind", w3);
  const Field dry_rho = read_start_dump_field(model, "read_dry_rho_in_w3", "rho", w3);
  const Field upward_wind = zero_field(model, FsKind::Wtheta, "upward_wind_in_wtheta");
  (void)read_start_dump_field(model, "read_upward_wind_in_wtheta", "upward_wind", wt);  // read, then set to zero below
  const Field theta_in = read_start_dump_field(model, "read_theta_in_wtheta", "theta", wt);
  const Field mv = read_start_dump_field(model, "read_mv_in_wtheta", "m_v", wt);
  const Field mcl = read_start_dump_field(model, "read_mcl_in_wtheta", "m_cl", wt);
  const Field mcf = read_start_dump_field(model, "read_mcf_in_wtheta", "m_cf", wt);
  const Field mrain = read_start_dump_field(model, "read_mr_in_wtheta", "m_r", wt);
  log_event("Physics: Initialised FD prognostic fields from UM2LFRic dump");

  // map_fd_to_prognostics
  builtins::setval_X(model.theta, theta_in);
  builtins::setval_X(model.rho, dry_rho);
  builtins::setval_X(model.mr[imr_v], mv);
  builtins::setval_X(model.mr[imr_cl], mcl);
  builtins::setval_X(model.mr[imr_s], mcf);
  builtins::setval_X(model.mr[imr_r], mrain);
  builtins::setval_c(model.mr[imr_ci], 0.0);
  builtins::setval_c(model.mr[imr_g], 0.0);
  builtins::setval_c(upward_wind, 0.0);
  set_wind(model, model.u, ew_wind, ns_wind, upward_wind);
  moist_dyn_factors(model);
  if (s.start_dump.sort_theta) psy::invoke(siop::sort_ref_kernel<r_def>{}, model.theta);
  if (s.start_dump.exner_method != "hydrostatic")
    throw std::runtime_error("gungho_model port: init_exner_method '" + s.start_dump.exner_method + "' is not ported");
  hydrostatic_balance(model, model.exner, model.rho, model.theta, model.u, model.moist_dyn, s.start_dump.eos_height, false, true,
                      nullptr);
  log_event("Gungho: Set prognostic fields from FD fields");
}

void start_dump_physics_fields(const Model& model, atm::Store& store) {
  // The fields read in place (setup_ancil_field adds the physics field itself to the dump's collection).
  const struct { const char* variable; const char* field; } in_place[] = {
      {"zh", "zh"}, {"area_fraction", "area_fraction"}, {"bulk_fraction", "bulk_fraction"},
      {"liquid_fraction", "liquid_fraction"}, {"frozen_fraction", "frozen_fraction"}, {"z0msea", "z0msea"}};
  for (const auto& e : in_place) {
    if (!store.has(e.field)) continue;
    atm::Fld& f = store[e.field];
    if (f.empty || !f.fs) continue;
    atm::import_field(f, read_start_dump_field(model, std::string("read_") + e.field, e.variable, f.fs), store.ncells);
  }
  if (store.config->get_string("chemistry", "chem_scheme", "none") == "strattrop")
    start_dump_chemistry_fields(model, store, store.config->path());
  // dust_transform_kernel: GLOMAP-mode dust from the two dust divisions of the dump
  {
    const auto& nml = *store.config;
    if (nml.get_string("section_choice", "aerosol", "none") != "um" ||
        nml.get_string("aerosol", "glomap_mode", "off") != "dust_and_clim")
      return;
    atm::Fld& n_acc = store["n_acc_ins"];
    atm::Fld& acc_du = store["acc_ins_du"];
    atm::Fld& n_cor = store["n_cor_ins"];
    atm::Fld& cor_du = store["cor_ins_du"];
    const Field dust1 = read_start_dump_field(model, "read_dust1_mmr", "dust1_mmr", n_acc.fs);
    const Field dust2 = read_start_dump_field(model, "read_dust2_mmr", "dust2_mmr", n_acc.fs);
    const auto d1 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dust1.data());
    const auto d2 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dust2.data());
    const double rhop = 2.65e+3, rgas = model.settings.rd;
    const double boltzmann = 1.3804e-23;
    const double pi = 4.0 * std::atan(1.0);
    const double kext6[6] = {652.797, 3626.7, 976.290, 260.675, 77.6338, 23.9075};
    const double kext2[2] = {700.367, 141.453};
    const double drep6c[6] = {1.42261347e-21, 4.49873508e-20, 1.42261347e-18, 4.49873508e-17, 1.42261347e-15, 4.49873508e-14};
    double p1[6] = {0.0, 0.035, 0.22, 0.745, 0.0, 0.0};
    double p2[6] = {0.0, 0.0, 0.0, 0.219, 0.781, 0.0};
    double sum1 = 0.0, sum2 = 0.0;
    for (int i = 0; i < 6; ++i) sum1 = sum1 + kext6[i] * p1[i];
    for (int i = 0; i < 6; ++i) sum2 = sum2 + kext6[i] * p2[i];
    for (int i = 0; i < 6; ++i) p1[i] = p1[i] * kext2[0] / sum1;
    for (int i = 0; i < 6; ++i) p2[i] = p2[i] * kext2[1] / sum2;
    const double volconst = 6.0 * boltzmann / (rhop * rgas * pi);
    // indices of the Fortran's 1-based p1(2), ... are one less here
    for (std::size_t i = 0; i < n_acc.r.size(); ++i) {
      const double bin6_2 = d1(i) * p1[1];
      const double bin6_3 = d1(i) * p1[2];
      const double bin6_4 = d1(i) * p1[3] + d2(i) * p2[3];
      const double bin6_5 = d2(i) * p2[4];
      n_acc.r[i] = volconst * (bin6_2 / drep6c[1] + (bin6_3 * 0.5) / drep6c[2]);
      n_cor.r[i] = volconst * ((bin6_3 * 0.5) / drep6c[2] + bin6_4 / drep6c[3] + bin6_5 / drep6c[4]);
      acc_du.r[i] = bin6_2 + bin6_3 * 0.5;
      cor_du.r[i] = bin6_3 * 0.5 + bin6_4 + bin6_5;
    }
  }
}

}  // namespace gungho_model
