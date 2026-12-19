// Lateral boundary conditions from a file: see lbc_file.hpp.
#include "apps/gungho_model/lbc_file.hpp"

#include <cfloat>
#include <cmath>
#include <map>
#include <stdexcept>

#include "apps/gungho_model/ancil.hpp"
#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/gungho_model_kernels.hpp"
#include "apps/gungho_model/lam.hpp"
#include "apps/gungho_model/physics.hpp"
#include "apps/gungho_model/split_combine_w2_field_kernels.hpp"
#include "apps/gungho_model/start_dump.hpp"
#include "apps/gungho_model/time_axis.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "infrastructure/psy.hpp"
#include "io/output.hpp"
#include "science/builtins.hpp"

namespace gungho_model {

using namespace lfric;
namespace anc = ancil;

struct LbcFileState {
  anc::Axis axis;
  anc::Date start, origin;
  double dt = 0.0;
  std::string path;
  Field h_u;                             // lbc_h_u: the horizontal wind (W2H)
  Field v_u;                             // lbc_v_u: set to zero (W2V; the Fortran's is on Wtheta, passed to the same kernel argument)
  Field q, qcl, qcf, qrain;              // the specific humidities (Wtheta)
  Field da;                              // get_da_at_w2
  std::array<Field, num_moist_factors> moist_dyn;  // lbc_moist_dyn
  Field qsum;
  // Through XIOS (read_field_time_var): each axis field's window of records, the owned columns, [(slot * ncol + c) * nlev + k]
  struct WindowData {
    std::vector<double> values;
    int ncol = 0, nlev = 0;
  };
  std::map<std::string, WindowData> window;
};

namespace {

// The order the fields were added to the time axis (create_lbc_fields: theta, exner, h_u, v_u, q, qcl, qcf, qrain)
const char* const axis_fields[] = {"lbc_theta", "lbc_exner", "lbc_h_u", "lbc_v_u", "lbc_q", "lbc_qcl", "lbc_qcf", "lbc_qrain"};

// A (time, levels, cells) variable of the file into a W3 or Wtheta field, from the two records of the window at the model date
void fill_cells(const Field& f, const anc::Variable& v, const anc::Window& w, const std::string& what) {
  const FunctionSpace& fs = f.fs();
  const Mesh& mesh = fs.mesh();
  const std::size_t nface = static_cast<std::size_t>(mesh.local_mesh().ncells_global);
  const std::size_t nlev = static_cast<std::size_t>(fs.kind() == FsKind::Wtheta ? mesh.nlayers() + 1 : mesh.nlayers());
  if (v.dims.size() != 3 || v.dims[1] != nlev || v.dims[2] != nface)
    throw std::runtime_error("lbc file: " + what + " is not (time, " + std::to_string(nlev) + " levels, " + std::to_string(nface) +
                             " cells)");
  Kokkos::View<r_def*, Kokkos::HostSpace> h("lbc", f.data().extent(0));
  Kokkos::deep_copy(h, 0.0);
  for (int cell = 0; cell < mesh.ncells_2d(); ++cell) {
    const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(cell));
    const int base = fs.dofmap_host(cell, 0);
    for (std::size_t k = 0; k < nlev; ++k) {
      const double f1 = v.values[(static_cast<std::size_t>(w.rec1) * nlev + k) * nface + gid];
      const double f2 = v.values[(static_cast<std::size_t>(w.rec2) * nlev + k) * nface + gid];
      h(base + static_cast<int>(k)) = anc::interpolate(w, f1, f2);
    }
  }
  Kokkos::deep_copy(f.data(), h);
  f.set_dirty();
}

// The same for the horizontal wind: a (time, levels, edges) variable into the four horizontal dofs of W2H, the edges of each cell
// in the order W, S, E, N, by the edge's global number
void fill_edges(const Field& f, const anc::Variable& v, const anc::Window& w, const std::string& what) {
  const FunctionSpace& fs = f.fs();
  const Mesh& mesh = fs.mesh();
  const std::size_t nlev = static_cast<std::size_t>(mesh.nlayers());
  if (v.dims.size() != 3 || v.dims[1] != nlev) throw std::runtime_error("lbc file: " + what + " is not (time, levels, edges)");
  const std::size_t nedge = v.dims[2];
  if (fs.ndf() != 4) throw std::runtime_error("lbc file: the horizontal wind is ported for the lowest order only");
  Kokkos::View<r_def*, Kokkos::HostSpace> h("lbc", f.data().extent(0));
  Kokkos::deep_copy(h, 0.0);
  for (int cell = 0; cell < mesh.ncells_2d(); ++cell)
    for (int df = 0; df < 4; ++df) {
      const std::size_t gid = static_cast<std::size_t>(mesh.local_mesh().edge_gid[mesh.local_mesh().edge_on_cell[cell][df]]);
      if (gid >= nedge) throw std::runtime_error("lbc file: " + what + " has fewer edges than the mesh");
      const int base = fs.dofmap_host(cell, df);
      for (std::size_t k = 0; k < nlev; ++k) {
        const double f1 = v.values[(static_cast<std::size_t>(w.rec1) * nlev + k) * nedge + gid];
        const double f2 = v.values[(static_cast<std::size_t>(w.rec2) * nlev + k) * nedge + gid];
        h(base + static_cast<int>(k)) = anc::interpolate(w, f1, f2);
      }
    }
  Kokkos::deep_copy(f.data(), h);
  f.set_dirty();
}

// read_field_time_var for the lbc axis: each field's <name>_data, the whole series of the owned columns (the face or edge
// domain, the vertical axis, then the time axis), -huge to RMDI, of which the window's records are kept. The fields are the
// Fortran's: lbc_v_u is on Wtheta there (the port's is W2V, set to zero after the read as the Fortran's is).
void receive_window(LbcFileState& st, io::Output& out) {
  const anc::Axis& a = st.axis;
  const int ntime = static_cast<int>(a.time_data.size());
  const int nwin = static_cast<int>(a.window.size());
  for (const char* name : axis_fields) {
    const std::string n(name);
    const bool edge = n == "lbc_h_u", half = n == "lbc_exner" || edge;
    const int ni = out.domain_ni(edge ? "edge" : "face");
    const int vl = out.axis_n_glo(half ? "vert_axis_half_levels" : "vert_axis_full_levels");
    std::vector<double> data = out.recv(n + "_data", ni * vl * ntime);
    for (double& x : data)
      if (x == -DBL_MAX) x = RMDI;
    LbcFileState::WindowData& wd = st.window[n];
    wd.ncol = ni;
    wd.nlev = vl;
    wd.values.assign(static_cast<std::size_t>(nwin) * ni * vl, 0.0);
    for (int j = 0; j < nwin; ++j) {
      const std::size_t t = static_cast<std::size_t>(a.window[static_cast<std::size_t>(j)]);
      for (int k = 0; k < vl; ++k)
        for (int c = 0; c < ni; ++c)
          wd.values[(static_cast<std::size_t>(j) * ni + c) * vl + k] = data[(t * vl + k) * ni + c];
    }
  }
}

// populate of a field from its window: the owned dofs (columns of nlev in dof order), halos dirty; the horizontally
// continuous W2H then exchanged to depth 1 (as read_field_time_var's window field is before the interpolation)
void fill_from_window(const Field& f, const LbcFileState::WindowData& wd, const anc::Axis& a, const anc::Window& w) {
  const FunctionSpace& fs = f.fs();
  if (wd.ncol * wd.nlev != fs.last_dof_owned())
    throw std::runtime_error("lbc file: the window of " + f.name() + " does not match the field's owned dofs");
  const std::size_t s1 = static_cast<std::size_t>(a.current_window - 1), s2 = static_cast<std::size_t>(a.current_window);
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  for (int c = 0; c < wd.ncol; ++c)
    for (int k = 0; k < wd.nlev; ++k) {
      const double f1 = wd.values[(s1 * wd.ncol + c) * wd.nlev + k], f2 = wd.values[(s2 * wd.ncol + c) * wd.nlev + k];
      h(static_cast<std::size_t>(c) * wd.nlev + k) = anc::interpolate(w, f1, f2);
    }
  Kokkos::deep_copy(f.data(), h);
  f.set_dirty();
  if (fs.kind() == FsKind::W2H) f.halo_exchange(1);
}

// populate_model_fields of the lbc time axis
void populate(Model& model, LbcFileState& st, const anc::Date& date) {
  LamFields& f = *model.lam;
  const anc::Window w = anc::window_of(st.axis, date, st.origin);
  const std::string& p = st.path;
  const bool netcdf = read_with_netcdf();
  const auto cells = [&](const char* name, const char* variable, const Field& dest) {
    log_event(std::string("Updating ") + name);
    if (netcdf) fill_cells(dest, anc::read_variable(p, variable), w, variable);
    else fill_from_window(dest, st.window.at(name), st.axis, w);
    io::dump_read_field("lbc", name, dest);
  };
  cells("lbc_theta", "theta", f.lbc_theta);
  cells("lbc_exner", "exner", f.lbc_exner);
  log_event("Updating lbc_h_u");
  if (netcdf) fill_edges(st.h_u, anc::read_variable(p, "h_wind"), w, "h_wind");
  else fill_from_window(st.h_u, st.window.at("lbc_h_u"), st.axis, w);
  io::dump_read_field("lbc", "lbc_h_u", st.h_u);
  log_event("Updating lbc_v_u");  // (read, and set to zero below: invoke_2 and invoke_3)
  cells("lbc_q", "q", st.q);
  cells("lbc_qcl", "qcl", st.qcl);
  cells("lbc_qcf", "qcf", st.qcf);
  cells("lbc_qrain", "qrain", st.qrain);
}

// update_fields: the window's records (read_window), through XIOS received here
void update_window(Model& model, LbcFileState& st) {
  anc::read_window(st.axis);
  if (read_with_netcdf()) return;
  if (!model.output) throw std::runtime_error("lbc file: reading the LBC file needs XIOS (use_xios_io)");
  receive_window(st, *model.output);
}

// combine_lbc_winds (extensive = .false.): lbc_u from the horizontal wind and the (zero) vertical one, times dA
void combine_lbc_winds(Model& model, LbcFileState& st) {
  LamFields& f = *model.lam;
  log_event("Combining winds ");
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  psy::invoke(sci_k::combine_w2_field_kernel<r_def>{}, f.lbc_u, st.h_u, st.v_u, psy::read_only(c.face_selector_ew, *c.w3_2d),
              psy::read_only(c.face_selector_ns, *c.w3_2d));
  builtins::inc_X_times_Y(f.lbc_u, st.da);
}

// map_lbc_inputs (lbc_bal_meth 'keep_exner_eos_lev', no sorting of theta)
void map_lbc_inputs(Model& model, LbcFileState& st) {
  LamFields& f = *model.lam;
  const Settings& s = model.settings;
  log_event("Recovering exner, and mixing ratios for LBCs.", LogLevel::Debug);
  // map_um_lbc_inputs: the mixing ratios from the specific humidities
  const Field& m_v = f.lbc_mr[imr_v];
  const Field& m_cl = f.lbc_mr[imr_cl];
  const Field& m_s = f.lbc_mr[imr_s];
  const Field& m_r = f.lbc_mr[imr_r];
  builtins::setval_c(st.qsum, 1.0);
  builtins::inc_X_minus_Y(st.qsum, st.q);
  builtins::inc_X_minus_Y(st.qsum, st.qcl);
  builtins::inc_X_minus_Y(st.qsum, st.qcf);
  builtins::inc_X_minus_Y(st.qsum, st.qrain);
  builtins::X_divideby_Y(m_v, st.q, st.qsum);
  builtins::X_divideby_Y(m_cl, st.qcl, st.qsum);
  builtins::X_divideby_Y(m_s, st.qcf, st.qsum);
  builtins::X_divideby_Y(m_r, st.qrain, st.qsum);
  // the moisture factors of the vapour alone
  const r_def recip_epsilon = gas_constant_h2o / s.rd;
  psy::invoke(init::moist_dyn_gas_kernel{recip_epsilon}, st.moist_dyn[gas_law], m_v);
  builtins::setval_c(st.moist_dyn[total_mass], 1.0);
  builtins::inc_X_plus_Y(st.moist_dyn[total_mass], m_v);
  builtins::setval_c(st.moist_dyn[water], 1.0);
  // lbc_bal_meth_keep_exner_eos_lev: the density is recomputed from the file's Exner pressure
  builtins::setval_c(f.lbc_rho, 0.2);
  hydrostatic_balance(model, f.lbc_exner, f.lbc_rho, f.lbc_theta, f.lbc_u, st.moist_dyn, s.lam.lbc_eos_height, true, false,
                      &f.lbc_w3);
}

// define_boundary_u
void define_boundary_u(Model& model) {
  LamFields& f = *model.lam;
  builtins::X_times_Y(f.boundary_u_driving, f.lbc_u, f.boundary_w2);
}

// the processing of the fields read (init_lbcs_file_alg's, and update_lbcs_file_alg's after the time axis)
void process(Model& model, LbcFileState& st) {
  builtins::setval_c(st.v_u, 0.0);  // (invoke_2, invoke_3)
  combine_lbc_winds(model, st);
  map_lbc_inputs(model, st);
  define_boundary_u(model);
}

}  // namespace

void lbc_file_initialise(Model& model) {
  const Settings& s = model.settings;
  LamFields& f = *model.lam;
  const NamelistFile nml(model.config_path);
  auto st = std::make_shared<LbcFileState>();
  st->path = s.lam.lbc_directory + "/" + s.lam.lbc_filename + ".nc";
  st->start = anc::parse_date(nml.get_string("time", "calendar_start"));
  st->origin = anc::parse_date(nml.get_string("time", "calendar_origin"));
  st->dt = s.dt;
  const auto wt = model.fs(FsKind::Wtheta);
  st->h_u = Field(model.fs(FsKind::W2H), "lbc_h_u");
  st->v_u = Field(model.fs(FsKind::W2V), "lbc_v_u");
  st->q = Field(wt, "lbc_q");
  st->qcl = Field(wt, "lbc_qcl");
  st->qcf = Field(wt, "lbc_qcf");
  st->qrain = Field(wt, "lbc_qrain");
  st->qsum = Field(wt, "qsum");
  for (int i = 0; i < num_moist_factors; ++i) st->moist_dyn[static_cast<std::size_t>(i)] = Field(wt, "lbc_moist_dyn");
  st->da = compute_da_at_w2(model);
  builtins::setval_c(f.lbc_u, 0.0);
  builtins::setval_c(f.lbc_rho, 0.0);
  builtins::setval_c(st->h_u, 0.0);

  // The "lbc" time axis (make_lbc_time_axis: not yearly, interpolating, a window of three records, population every second);
  // init_variable_fields: setup, align, read the window and populate at the start date
  anc::Axis& a = st->axis;
  a.name = "lbc_time";
  a.path = st->path;
  a.yearly = false;
  a.population.seconds = 1.0;
  for (const char* n : axis_fields) a.fields.push_back({n, n, false});
  // (a restart sets the axis up at the clock's date, timestep_start - 1 steps after the calendar start)
  const anc::Date init_date = model.config.io.checkpoint_read
                                  ? anc::date_from_seconds(st->start.seconds() + static_cast<double>(model.timestep) * s.dt)
                                  : st->start;
  anc::setup_axis(a, init_date, st->origin, anc::file_update_frequency(nml.path(), "lbc", s.dt));
  update_window(model, *st);
  populate(model, *st, init_date);
  process(model, *st);
  f.file = st;
}

void lbc_file_update(Model& model, const int timestep) {
  LbcFileState& st = *model.lam->file;
  anc::Axis& a = st.axis;
  // the XIOS date: the start date plus the steps taken (the clock has ticked to the end of the step)
  const anc::Date model_date = anc::date_from_seconds(st.start.seconds() + static_cast<double>(timestep) * st.dt);
  const double now = model_date.seconds();
  // time_axis%step
  while (!(now <= a.next_population.seconds())) a.next_population = anc::add(a.next_population, a.population);
  if (a.next_update.seconds() <= now) {
    update_window(model, st);
    a.next_update = anc::add(model_date, a.update);
  }
  if (!(a.time_data[0].seconds() <= now && now < a.time_data[1].seconds())) anc::shift_forward(a);
  // populate_fields
  if (a.next_population.seconds() <= now) populate(model, st, model_date);
  process(model, st);
}

}  // namespace gungho_model
