// Nudging towards a reference file: see nudging.hpp.
//
// The Fortran keeps the file's fields (surface_pressure_nudging_ext_ref, temperature_nudging_ext_ref, u_nudging_ext_ref and
// v_nudging_ext_ref: W3 fields on the 2D mesh with 137 values per cell) in its derived fields and fills them on the
// "nudging" time axis; each step external_forcing_alg interpolates them to the model's levels (set_nudging_reference_fields),
// finds the tropopause (set_nudging_trop_level) and relaxes theta and the wind components towards the result (nudging_alg).
#include "apps/gungho_model/nudging.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/ancil.hpp"
#include "apps/gungho_model/column_physics.hpp"
#include "apps/gungho_model/ecmwf_levels.hpp"
#include "apps/gungho_model/physics.hpp"
#include "apps/gungho_model/time_axis.hpp"
#include "driver/coordinates.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "io/output.hpp"
#include "physics/fortran.hpp"
#include "physics/kernels/locate_tropopause.hpp"
#include "science/builtins.hpp"
#include "science/dynamics_kernels.hpp"
#include "science/intergrid.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;
namespace anc = ancil;

struct NudgingState {
  anc::Axis axis;
  anc::Date start, origin;
  double dt = 0.0;
  std::string path;
  int nlev = 0;                               // num_ref_data_levels
  std::vector<double> lnsp, t, u, v;          // the file's fields (by local cell; the levels are the fastest index)
  // Through XIOS: each field's records of the window (read_field_time_var's window), (record, cell, level) with the levels fastest
  struct WindowData {
    std::vector<double> values;
    int nk = 0;
  };
  WindowData win_lnsp, win_t, win_u, win_v;
  Field theta_ref, u_ref, v_ref;              // the reference fields on the model's levels
  std::vector<double> weights_w3, weights_wt;  // get_nudging_weights
  std::vector<double> conv_weights;           // get_convolution_weights: (2 depth + 1)^2 values a cell, the cell's stencil weights first
  // The nudging mesh: the prime mesh, or with coarse_nudging a coarser mesh of the file (its own meshes, coordinates and
  // the map from its cells to the prime mesh's), and its W3 and Wtheta spaces
  bool coarse = false;
  std::unique_ptr<MeshLevel> level;
  const Meshes* meshes = nullptr;
  const Coordinates* coords = nullptr;
  std::shared_ptr<const FunctionSpace> w3, wth;
  Field height_wth;                           // coarse nudging: get_height_fv on the nudging mesh (set_nudging_trop_level)
};

namespace {

double* P(const Field& f) { return f.data().data(); }

// A variable of the file at the model date, from the two records of the window: (levels, time, cells) for a 3D one,
// (time, cells) for a 2D one, into the cell-major arrays of the state
void fill_ext(const NudgingState& st, std::vector<double>& dest, const anc::Variable& v, const anc::Window& w, const int nlev,
              const std::string& what) {
  const Mesh& mesh = *st.meshes->prime;
  const std::size_t nface = static_cast<std::size_t>(mesh.local_mesh().ncells_global);
  const std::size_t nl = static_cast<std::size_t>(nlev);
  const bool is3d = nlev > 0;
  const std::size_t ntime = is3d ? (v.dims.size() == 3 ? v.dims[1] : 0) : (v.dims.size() == 2 ? v.dims[0] : 0);
  if (is3d ? (v.dims.size() != 3 || v.dims[0] != nl || v.dims[2] != nface) : (v.dims.size() != 2 || v.dims[1] != nface))
    throw std::runtime_error("nudging file: " + what + " is not (" + (is3d ? std::to_string(nlev) + " levels, " : std::string()) +
                             "time, " + std::to_string(nface) + " cells)");
  const std::size_t nk = is3d ? nl : 1;
  dest.assign(static_cast<std::size_t>(mesh.ncells_2d()) * nk, 0.0);
  for (int cell = 0; cell < mesh.ncells_2d(); ++cell) {
    const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(cell));
    for (std::size_t k = 0; k < nk; ++k) {
      const std::size_t i1 = (k * ntime + static_cast<std::size_t>(w.rec1)) * nface + gid;
      const std::size_t i2 = (k * ntime + static_cast<std::size_t>(w.rec2)) * nface + gid;
      dest[static_cast<std::size_t>(cell) * nk + k] = anc::interpolate(w, v.values[i1], v.values[i2]);
    }
  }
}

// read_field_time_var for the nudging axis: each field's <name>_data, the whole series of the owned cells (the face domain of
// the nudging mesh, the time axis, then for a 3D field the nudging_levels axis), -huge to RMDI, of which the window's records are kept
void receive_window(NudgingState& st, const Settings::Nudging& n, io::Output& out) {
  const anc::Axis& a = st.axis;
  const int ntime = static_cast<int>(a.time_data.size());
  const int nwin = static_cast<int>(a.window.size());
  const std::string domain = st.coarse ? n.mesh_name + "_face" : std::string("face");
  const int ni = out.domain_ni(domain);
  if (ni != st.meshes->prime->last_edge_cell())
    throw std::runtime_error("nudging file: the XIOS domain " + domain + " has " + std::to_string(ni) + " cells, the mesh owns " +
                             std::to_string(st.meshes->prime->last_edge_cell()));
  const auto receive = [&](const char* field, NudgingState::WindowData& wd, const bool is3d) {
    const int nk = is3d ? out.axis_n_glo("nudging_levels") : 1;
    if (is3d && nk != st.nlev) throw std::runtime_error("nudging file: the axis nudging_levels is not num_ref_data_levels long");
    std::vector<double> data = out.recv(std::string(field) + "_data", ni * ntime * nk);
    for (double& x : data)
      if (x == -DBL_MAX) x = RMDI;
    wd.nk = nk;
    wd.values.assign(static_cast<std::size_t>(nwin) * ni * nk, 0.0);
    for (int j = 0; j < nwin; ++j) {
      const std::size_t t = static_cast<std::size_t>(a.window[static_cast<std::size_t>(j)]);
      for (int k = 0; k < nk; ++k)
        for (int c = 0; c < ni; ++c)
          wd.values[(static_cast<std::size_t>(j) * ni + c) * nk + k] = data[(static_cast<std::size_t>(k) * ntime + t) * ni + c];
    }
  };
  receive("surface_pressure_nudging_ext_ref", st.win_lnsp, false);
  receive("temperature_nudging_ext_ref", st.win_t, true);
  receive("u_nudging_ext_ref", st.win_u, true);
  receive("v_nudging_ext_ref", st.win_v, true);
}

// update_fields: the window's records (read_window), through XIOS received here
void update_window(Model& model, NudgingState& st) {
  anc::read_window(st.axis);
  if (read_with_netcdf()) return;
  if (!model.output) throw std::runtime_error("nudging: reading the nudging file needs XIOS (use_xios_io)");
  receive_window(st, model.settings.nudging, *model.output);
}

// populate_model_fields of the nudging time axis (the fields in the order they were added to it): the owned cells from the
// interpolation of the window's two records (through XIOS), or of every cell from the file's variable (LFRIC_READ_NETCDF)
void populate(Model& model, NudgingState& st, const anc::Date& date) {
  const anc::Window w = anc::window_of(st.axis, date, st.origin);
  const Settings::Nudging& n = model.settings.nudging;
  const bool netcdf = read_with_netcdf();
  const auto upd = [&](const char* name, const char* variable, std::vector<double>& dest, const NudgingState::WindowData& wd, int nlev) {
    log_event(std::string("Updating ") + name);
    if (netcdf) {
      fill_ext(st, dest, anc::read_variable(st.path, variable), w, nlev, variable);
    } else {
      const std::size_t s1 = static_cast<std::size_t>(st.axis.current_window - 1), s2 = static_cast<std::size_t>(st.axis.current_window);
      // (the owned cells first in the local order: the halo cells are left zero, as the Fortran's halos are left unread)
      const std::size_t ncell = static_cast<std::size_t>(st.meshes->prime->last_edge_cell()), nk = static_cast<std::size_t>(wd.nk);
      dest.assign(static_cast<std::size_t>(st.meshes->prime->ncells_2d()) * nk, 0.0);
      for (std::size_t i = 0; i < ncell * nk; ++i)
        dest[i] = anc::interpolate(w, wd.values[s1 * ncell * nk + i], wd.values[s2 * ncell * nk + i]);
    }
    // (the owned cells, which are those read through XIOS)
    io::dump_read_values("nudging", name, dest.data(), static_cast<std::size_t>(st.meshes->prime->last_edge_cell()) * (nlev > 0 ? nlev : 1));
  };
  upd("surface_pressure_nudging_ext_ref", "LNSP", st.lnsp, st.win_lnsp, 0);
  upd("temperature_nudging_ext_ref", "T", st.t, st.win_t, n.num_ref_data_levels);
  upd("u_nudging_ext_ref", "U", st.u, st.win_u, n.num_ref_data_levels);
  upd("v_nudging_ext_ref", "V", st.v, st.win_v, n.num_ref_data_levels);
}

// get_nudging_weights: the vertical weights of the nudging, for W3 (nlayers values) or Wtheta (nlayers + 1)
std::vector<double> nudging_weights(const Settings::Nudging& n, const int nl, const bool w3) {
  constexpr double eps_int = 0.1;
  const double w3_offset = w3 ? 0.5 : 0.0;
  const double taper_bottom = double(n.level_taper_bottom), nudging_bottom = double(n.level_bottom);
  const double nudging_top = double(n.level_top), taper_top = double(n.level_taper_top);
  std::vector<double> weights(static_cast<std::size_t>(nl));
  for (int k = 0; k < nl; ++k) {
    const double k_real = double(k) + w3_offset;
    double& w = weights[static_cast<std::size_t>(k)];
    if (k_real < taper_bottom + eps_int && k_real < nudging_bottom + eps_int) {
      w = 0.0;
    } else if (k_real < nudging_bottom + eps_int) {
      w = (k_real - taper_bottom) / physics::fmax2(1.0, nudging_bottom - taper_bottom);
    } else if (k_real < nudging_top + eps_int) {
      w = 1.0;
    } else if (k_real < taper_top + eps_int) {
      w = 1.0 - (k_real - nudging_top) / physics::fmax2(1.0, taper_top - nudging_top);
    } else {
      w = 0.0;
    }
  }
  return weights;
}

// compute_nudging_spinup_factor
double spinup_factor(const Settings::Nudging& n, const double time) {
  const double time_hours = time / 3600.0;
  if (time_hours < n.spinup_start) return 0.0;
  if (time_hours < n.spinup_end) return (time_hours - n.spinup_start) / (n.spinup_end - n.spinup_start);
  if (time_hours < n.stop_time) return 1.0;
  return 0.0;
}

// nudging_ecmwf_vert_interp_code for one column (the arrays are the column's: the file's level 0 first, the model's level 0
// first; press_in_w3(1) of the first search is the Fortran's, not level 0)
void vert_interp(const int nlayers, double* theta_mod, double* u_mod, double* v_mod, const double* t_nudge, const double* u_nudge,
                 const double* v_nudge, const double* exner_wth, const double* exner_w3, const double ln_surfp, const double p_zero,
                 const double kappa, const int nudge_levels) {
  const double* ak_ec = nudge_levels == 137 ? ecmwf::ak_ec_137 : ecmwf::ak_ec_137_50;
  const double* bk_ec = nudge_levels == 137 ? ecmwf::bk_ec_137 : ecmwf::bk_ec_137_50;
  std::vector<double> ak_int(static_cast<std::size_t>(nudge_levels)), bk_int(ak_int), p_nudge(ak_int), theta_int(ak_int),
      u_int(ak_int), v_int(ak_int);
  // 1-based, as the Fortran
  const auto A = [](std::vector<double>& x, int i) -> double& { return x[static_cast<std::size_t>(i - 1)]; };
  for (int k = 1; k <= nudge_levels; ++k) {
    const int j = nudge_levels + 1 - k;
    A(ak_int, k) = 0.5 * (ak_ec[j - 1] + ak_ec[j]);
    A(bk_int, k) = 0.5 * (bk_ec[j - 1] + bk_ec[j]);
    A(p_nudge, k) = A(ak_int, k) + A(bk_int, k) * std::exp(ln_surfp);
  }
  std::vector<double> press_wth(static_cast<std::size_t>(nlayers)), press_w3(static_cast<std::size_t>(nlayers));  // (1:nlayers), (0:nlayers-1)
  const double inv_kappa = 1.0 / kappa;
  for (int k = 0; k <= nlayers - 1; ++k) {
    const int kth = k + 1;
    press_wth[static_cast<std::size_t>(kth - 1)] = p_zero * physics::frpow(exner_wth[kth], inv_kappa);
    press_w3[static_cast<std::size_t>(k)] = p_zero * physics::frpow(exner_w3[k], inv_kappa);
  }
  for (int k = 0; k <= nudge_levels - 1; ++k) {
    A(theta_int, k + 1) = t_nudge[k] * physics::frpow(p_zero / A(p_nudge, k + 1), kappa);
    A(u_int, k + 1) = u_nudge[k];
    A(v_int, k + 1) = v_nudge[k];
  }
  const auto pw = [&](int k) { return press_w3[static_cast<std::size_t>(k)]; };       // press_in_w3(k)
  const auto pt = [&](int kth) { return press_wth[static_cast<std::size_t>(kth - 1)]; };  // press_in_wth(kth)
  int l = 1, m = l + 1, lth = 1, mth = lth + 1;
  while (pw(1) < A(p_nudge, m) && m < nudge_levels) {
    l = l + 1;
    m = l + 1;
  }
  while (pt(1) < A(p_nudge, mth) && mth < nudge_levels) {
    lth = lth + 1;
    mth = lth + 1;
  }
  for (int k = 0; k <= nlayers - 1; ++k) {
    const int kth = k + 1;
    double step_w3 = std::log(pw(k)) - std::log(A(p_nudge, l));
    step_w3 = step_w3 / (std::log(A(p_nudge, l + 1)) - std::log(A(p_nudge, l)));
    double step_wth = std::log(pt(kth)) - std::log(A(p_nudge, lth));
    step_wth = step_wth / (std::log(A(p_nudge, lth + 1)) - std::log(A(p_nudge, lth)));
    step_w3 = physics::fmax2(physics::fmin2(step_w3, 2.0), -1.0);
    step_wth = physics::fmax2(physics::fmin2(step_wth, 2.0), -1.0);
    double delta = A(u_int, m) - A(u_int, l);
    u_mod[k] = A(u_int, l) + delta * step_w3;
    delta = A(v_int, m) - A(v_int, l);
    v_mod[k] = A(v_int, l) + delta * step_w3;
    delta = A(theta_int, mth) - A(theta_int, lth);
    theta_mod[kth] = A(theta_int, lth) + delta * step_wth;
    if (kth < nlayers) {
      mth = lth + 1;
      while (pt(kth + 1) < A(p_nudge, mth) && mth < nudge_levels) {
        lth = lth + 1;
        mth = lth + 1;
      }
    }
    if (k < nlayers - 1) {
      m = l + 1;
      while (pw(k + 1) < A(p_nudge, m) && m < nudge_levels) {
        l = l + 1;
        m = l + 1;
      }
    }
  }
  theta_mod[0] = theta_mod[1];
}

// map_scalar_intermesh from the prime mesh to the nudging mesh (a restriction: the nudging mesh has fewer cells), into a new field
// of the nudging mesh's space for the field's kind
Field restrict_to_nudging(const NudgingState& st, const Field& fine, const char* name) {
  const Field coarse(fine.fs().kind() == FsKind::Wtheta ? st.wth : st.w3, name);
  ops::restrict_scalar_unweighted(coarse, fine, st.level->map_to_finer);
  return coarse;
}

// prolong_scalar_simple with recovery_order_linear (invoke_prolong_scalar_linear_kernel_type with a depth 1 cross stencil and
// prolong_scalar_linear_kernel_code): fine = a linear reconstruction of coarse about each coarse cell's value from its four
// neighbours; a cell without all four neighbours (a corner of the cubed sphere) takes the coarse value. The Fortran tests
// `2*y_idx == ncell_fine_per_coarse_y` for the central row (not `... + 1` as for x): reproduced as written (harmless: in the central
// row of an odd ratio y_fine is exactly 0, and for an even ratio the test is never true).
void prolong_scalar_linear(const Field& fine, const Field& coarse, const MeshMap& map) {
  builtins::setval_c(fine, 0.0);
  ops::exchange_if_dirty(coarse);
  const FunctionSpace& cfs = coarse.fs();
  const FunctionSpace& ffs = fine.fs();
  const StencilDofmap& cross = cfs.stencil_cross(1);
  const auto size_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), cross.local_size);
  const auto smap_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), cross.dofmap);
  const auto cell_map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), map.cell_map);
  const int nx_i = map.ncpc_x, ny_i = map.ncpc_y;
  const double nx = double(nx_i), ny = double(ny_i);
  const int top_df = cfs.nlayers() - 2 + cfs.ndf();
  const double* c = P(coarse);
  double* f = P(fine);
  // the owned coarse cells (the Fortran's intergrid loop; a halo cell's fine cells need not be on this process); the fine halos are left dirty
  for (int cell = 0; cell < cfs.mesh().last_edge_cell(); ++cell) {
    const int base = cfs.dofmap_host(cell, 0);
    const bool full = size_h(cell) == 5;
    for (int y_idx = 1; y_idx <= ny_i; ++y_idx)
      for (int x_idx = 1; x_idx <= nx_i; ++x_idx) {
        const int fbase = ffs.dofmap_host(cell_map(cell, x_idx - 1, y_idx - 1), 0);
        for (int k = 0; k <= top_df; ++k) {
          const double coeff_c = c[base + k];
          if (!full) {
            f[fbase + k] = coeff_c;
            continue;
          }
          const double x_fine = double(x_idx) - 0.5 - 0.5 * nx;
          const double y_fine = double(y_idx) - 0.5 - 0.5 * ny;
          double coeff_a, coeff_b;
          if (2 * x_idx < nx_i + 1) {
            coeff_a = -(c[smap_h(cell, 1, 0) + k] - coeff_c) / nx;
          } else if (2 * x_idx == nx_i + 1) {
            coeff_a = 0.0;
          } else {
            coeff_a = (c[smap_h(cell, 3, 0) + k] - coeff_c) / nx;
          }
          if (2 * y_idx < ny_i + 1) {
            coeff_b = -(c[smap_h(cell, 4, 0) + k] - coeff_c) / ny;
          } else if (2 * y_idx == ny_i) {
            coeff_b = 0.0;
          } else {
            coeff_b = (c[smap_h(cell, 2, 0) + k] - coeff_c) / ny;
          }
          f[fbase + k] = coeff_a * x_fine + coeff_b * y_fine + coeff_c;
        }
      }
  }
  fine.set_dirty();
}

// set_nudging_reference_fields
void set_reference_fields(Model& model, NudgingState& st, const Field& exner_in_wth_fine) {
  const Settings& s = model.settings;
  const auto wth = st.wth, w3 = st.w3;
  const int nl = w3->nlayers(), nc = w3->ncell(), nlev = st.nlev;
  // coarse nudging: the Exner fields mapped to the nudging mesh
  Field exner_wth_c, exner_w3_c;
  if (st.coarse) {
    exner_wth_c = restrict_to_nudging(st, exner_in_wth_fine, "exner_in_wth_coarse");
    exner_w3_c = restrict_to_nudging(st, model.exner, "exner_in_w3_coarse");
  }
  const Field& exner_in_wth = st.coarse ? exner_wth_c : exner_in_wth_fine;
  const Field& exner_in_w3 = st.coarse ? exner_w3_c : model.exner;
  // (the owned cells: through XIOS only they are read; the NetCDF path filled the halo cells as well)
  const int nc_ref = read_with_netcdf() ? nc : w3->mesh().last_edge_cell();
  for (int c = 0; c < nc_ref; ++c) {
    const int bt = wth->dofmap_host(c, 0), b3 = w3->dofmap_host(c, 0);
    const std::size_t i = static_cast<std::size_t>(c) * static_cast<std::size_t>(nlev);
    vert_interp(nl, P(st.theta_ref) + bt, P(st.u_ref) + b3, P(st.v_ref) + b3, st.t.data() + i, st.u.data() + i, st.v.data() + i,
                P(exner_in_wth) + bt, P(exner_in_w3) + b3, st.lnsp[static_cast<std::size_t>(c)], s.p_zero, s.kappa, nlev);
  }
  st.theta_ref.set_dirty();
  st.u_ref.set_dirty();
  st.v_ref.set_dirty();
}

// set_nudging_trop_level: locate_tropopause_alg, then no lower than nudging_min_tropopause_level
std::vector<int32_t> trop_level_of(Model& model, const NudgingState& st, const Field& exner_in_wth_fine) {
  const Settings::Nudging& n = model.settings.nudging;
  const auto wth = st.wth, w3 = st.w3;
  const int nl = w3->nlayers(), nc = w3->ncell();
  std::vector<int32_t> trop(static_cast<std::size_t>(nc), 0);
  if (n.min_tropopause_level < n.level_taper_top) {
    // coarse nudging: theta and Exner mapped to the nudging mesh, the heights those of the nudging mesh
    Field theta_c, exner_c;
    if (st.coarse) {
      exner_c = restrict_to_nudging(st, exner_in_wth_fine, "exner_coarse");
      theta_c = restrict_to_nudging(st, model.theta, "theta_coarse");
    }
    const Field& theta = st.coarse ? theta_c : model.theta;
    const Field& exner = st.coarse ? exner_c : exner_in_wth_fine;
    const Field& height = st.coarse ? st.height_wth : model.height_wth;
    for (int c = 0; c < nc; ++c) {
      const int32_t map_wth = wth->dofmap_host(c, 0) + 1, map_2d = c + 1;
      physics::locate_tropopause_code(nl, P(theta), P(exner), P(height), trop.data(), 2, int32_t(theta.data().extent(0)), &map_wth, 1,
                                      nc, &map_2d);
    }
    for (int32_t& t : trop) t = std::max(n.min_tropopause_level, t);
  } else {
    for (int32_t& t : trop) t = n.min_tropopause_level;
  }
  return trop;
}

// newtonian_nudging_code over every column of a field of space `fs_kind`
void newtonian_nudging(const Model& model, const Field& increment, const Field& field_in, const Field& field_ref,
                       const std::vector<double>& vert_weights, const std::vector<int32_t>& trop, const double time_weight) {
  const Settings::Nudging& n = model.settings.nudging;
  const FunctionSpace& fs = increment.fs();
  const bool wtheta = fs.kind() == FsKind::Wtheta;
  const int nlayers = fs.nlayers(), nc = fs.ncell();
  const int ndf_3d = wtheta ? 2 : 1;
  const int nl = nlayers - 2 + ndf_3d;
  builtins::setval_c(increment, 0.0);
  for (int c = 0; c < nc; ++c) {
    const int min_level_loc = std::max(n.level_taper_bottom, 0);
    const int max_level_loc = std::max(std::min(std::min(n.level_taper_top, trop[static_cast<std::size_t>(c)] - 2 + ndf_3d), nl), 0);
    const int base = fs.dofmap_host(c, 0);
    double* inc = P(increment) + base;
    const double* in = P(field_in) + base;
    const double* ref = P(field_ref) + base;
    for (int k = min_level_loc; k <= max_level_loc; ++k) inc[k] = ((ref[k] - in[k]) * time_weight) * vert_weights[static_cast<std::size_t>(k)];
  }
  increment.set_dirty();
}

// get_convolution_weights (convolution_2d_weights_code over every cell of the 2D mesh): for each cell the weights of the
// cells of its REGION stencil, a sum of Legendre polynomials of the central angle between the cell centres (wavenumbers
// spectral_kmin to spectral_kmax) times a Gaussian envelope, normalised to a sum of one
std::vector<double> convolution_weights(Model& model, const NudgingState& st) {
  const Settings::Nudging& n = model.settings.nudging;
  const lfric::Coordinates& cc = *st.coords;
  if (!st.meshes->prime->is_spherical()) throw std::runtime_error("Spectral nudging only implemented for spherical geometry");
  if (cc.transform.xyz || cc.transform.to_stretch) throw std::runtime_error("nudging: the weights are ported for native spherical coordinates only");
  ops::check_coordinates(cc);
  const int depth = n.spectral_stencil_extent;
  const int ndata = (2 * depth + 1) * (2 * depth + 1);
  const FunctionSpace& wx = cc.chi[0].fs();
  const Mesh& mesh = *st.meshes->prime;
  const int nc = mesh.last_halo_cell(mesh.halo_depth());
  const auto host = [](const Field& g) {
    const auto mm = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), g.data());
    return std::vector<double>(mm.data(), mm.data() + mm.extent(0));
  };
  const std::vector<double> chi1 = host(cc.chi[0]), chi2 = host(cc.chi[1]), chi3 = host(cc.chi[2]), pid = host(cc.panel_id);
  // basis_chi(1, df, 1): the chi basis functions at the nodal point of W3 on the 2D mesh
  const auto fs2d = model.spaces.get_fs(st.meshes->twod, 0, 0, FsKind::W3);
  const std::vector<std::array<double, 3>> centre = {fs2d->nodal_coords(0)};
  const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(centre, false));
  // the longitude and latitude of the centre of every cell (the chi of its bottom layer through chi2llr)
  std::vector<double> lon(static_cast<std::size_t>(nc)), lat(lon);
  for (int c = 0; c < nc; ++c) {
    double a = 0.0, b = 0.0, h = 0.0;
    for (int df = 0; df < wx.ndf(); ++df) {
      a = a + basis(0, df, 0) * chi1[static_cast<std::size_t>(wx.dofmap_host(c, df))];
      b = b + basis(0, df, 0) * chi2[static_cast<std::size_t>(wx.dofmap_host(c, df))];
      h = h + basis(0, df, 0) * chi3[static_cast<std::size_t>(wx.dofmap_host(c, df))];
    }
    const int ipanel = static_cast<int>(pid[static_cast<std::size_t>(cc.panel_id.fs().dofmap_host(c, 0))]);
    double radius;
    lfric::kernels::chi2llr(cc.transform, a, b, h, ipanel, lon[static_cast<std::size_t>(c)], lat[static_cast<std::size_t>(c)], radius);
  }
  const FunctionSpace& w3 = *st.w3;
  const StencilDofmap& sten = w3.stencil_region(depth);
  const auto size_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), sten.local_size);
  // the stencil's cells, by local cell number: the dofmap holds the dofs, so find them from the W3 dofmap (one dof a cell)
  std::vector<int> cell_of_dof(static_cast<std::size_t>(w3.undf()), -1);
  for (int c = 0; c < nc; ++c) cell_of_dof[static_cast<std::size_t>(w3.dofmap_host(c, 0))] = c;
  const auto map_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), sten.dofmap);
  const double kmax = n.spectral_kmax, kmin = n.spectral_kmin, sigma = n.spectral_envelope_width;
  const int ncell = mesh.last_edge_cell();  // the owned cells: the convolution is done on those (the halos of its increment are then dirty)
  std::vector<double> weights(static_cast<std::size_t>(ncell) * static_cast<std::size_t>(ndata), 0.0);
  for (int cell = 0; cell < ncell; ++cell) {
    const std::size_t lc = static_cast<std::size_t>(cell);
    double* w = weights.data() + lc * static_cast<std::size_t>(ndata);
    const int stencil_size = size_h(cell);
    for (int i = 0; i < stencil_size; ++i) {
      const int ic = cell_of_dof[static_cast<std::size_t>(map_h(cell, i, 0))];
      const std::size_t li = static_cast<std::size_t>(ic);
      double dist;
      if (std::fabs(lon[lc] - lon[li]) < 10.0 * std::numeric_limits<double>::epsilon() &&
          std::fabs(lat[lc] - lat[li]) < 10.0 * std::numeric_limits<double>::epsilon()) {
        dist = 0.0;
      } else {
        // central_angle
        const double deltalong = lon[li] - lon[lc];
        dist = std::acos(std::sin(lat[lc]) * std::sin(lat[li]) + std::cos(lat[lc]) * std::cos(lat[li]) * std::cos(deltalong));
      }
      const double cos_dist = std::cos(dist);
      w[i] = 0.0;
      const double P_0 = 1.0, P_1 = cos_dist;
      if (n.spectral_kmin == 0) w[i] = w[i] + 1.0 / (4.0 * PI) * P_0;
      if (n.spectral_kmin <= 1 && n.spectral_kmax >= 1) w[i] = w[i] + 3.0 / (4.0 * PI) * P_1;
      double P_lm2 = P_0, P_lm1 = P_1;
      if (n.spectral_kmax >= 2) {
        for (int l = 2; l <= n.spectral_kmax; ++l) {
          const double l_real = double(l);
          const double P_l = ((2.0 * l_real - 1.0) * cos_dist * P_lm1 - (l_real - 1.0) * P_lm2) / l_real;
          w[i] = w[i] + ((2.0 * l_real + 1.0) / (4.0 * PI) * P_l);
          P_lm2 = P_lm1;
          P_lm1 = P_l;
        }
      }
      const double x = dist / sigma;
      w[i] = w[i] * std::exp(-0.5 * (x * x));
    }
    double sum_weights = 0.0;
    for (int i = 0; i < stencil_size; ++i) sum_weights = sum_weights + w[i];
    if (std::fabs(sum_weights) > 0.0)
      for (int i = 0; i < stencil_size; ++i) w[i] = w[i] / sum_weights;
  }
  (void)kmax;
  (void)kmin;
  return weights;
}

// convolution_2d_code over every column: the weighted sum of the difference field over the cell's stencil, times the time
// and vertical weights
void convolution_nudging(Model& model, NudgingState& st, const Field& increment, const Field& field_diff,
                         const std::vector<double>& vert_weights, const std::vector<int32_t>& trop, const double time_weight) {
  const Settings::Nudging& n = model.settings.nudging;
  if (st.conv_weights.empty()) st.conv_weights = convolution_weights(model, st);
  const FunctionSpace& fs = increment.fs();
  const bool wtheta = fs.kind() == FsKind::Wtheta;
  const int nlayers = fs.nlayers(), nc = fs.mesh().last_edge_cell();  // owned cells (as the Fortran's loop over a discontinuous field's cells)
  const int ndf_3d = wtheta ? 2 : 1;
  const int nl = nlayers - 2 + ndf_3d;
  const int depth = n.spectral_stencil_extent;
  const int ndata = (2 * depth + 1) * (2 * depth + 1);
  const StencilDofmap& stencil = fs.stencil_region(depth);
  const auto size_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), stencil.local_size);
  const auto map_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), stencil.dofmap);
  builtins::setval_c(increment, 0.0);
  if (field_diff.is_dirty(depth)) field_diff.halo_exchange(depth);  // psykal_lite's invoke_convolution_2d_kernel_type: to the stencil's depth
  for (int c = 0; c < nc; ++c) {
    const int min_level_loc = std::max(n.level_taper_bottom, 0);
    const int max_level_loc = std::max(std::min(std::min(n.level_taper_top, trop[static_cast<std::size_t>(c)] - 2 + ndf_3d), nl), 0);
    double* inc = P(increment) + fs.dofmap_host(c, 0);
    const double* diff = P(field_diff);
    const double* w = st.conv_weights.data() + static_cast<std::size_t>(c) * static_cast<std::size_t>(ndata);
    for (int i = 0; i < size_h(c); ++i) {
      const int base = map_h(c, i, 0);
      for (int k = min_level_loc; k <= max_level_loc; ++k) inc[k] = inc[k] + diff[base + k] * w[i];
    }
    for (int k = min_level_loc; k <= max_level_loc; ++k) inc[k] = (inc[k] * time_weight) * vert_weights[static_cast<std::size_t>(k)];
  }
  increment.set_dirty();
}

// nudging_alg: the increment of one field towards its reference
void nudging_alg(Model& model, NudgingState& st, const Field& increment, const Field& field_in, const Field& field_ref,
                 const std::vector<double>& vert_weights, const std::vector<int32_t>& trop, const double time_weight) {
  // coarse nudging: the field to be nudged is mapped to the nudging mesh, the increment computed there and prolonged back
  Field in_c, inc_c;
  if (st.coarse) {
    in_c = restrict_to_nudging(st, field_in, "coarse_field_in");
    inc_c = Field(field_ref.fs_ptr(), "coarse_increment");
  }
  const Field& in = st.coarse ? in_c : field_in;
  const Field& inc = st.coarse ? inc_c : increment;
  if (model.settings.nudging.method == "newtonian") {
    newtonian_nudging(model, inc, in, field_ref, vert_weights, trop, time_weight);
  } else {
    const Field diff(field_ref.fs_ptr(), "coarse_field_diff");
    builtins::X_minus_Y(diff, field_ref, in);
    convolution_nudging(model, st, inc, diff, vert_weights, trop, time_weight);
  }
  if (st.coarse) prolong_scalar_linear(increment, inc_c, st.level->map_to_finer);
}

}  // namespace

void nudging_initialise(Model& model) {
  const Settings& s = model.settings;
  if (!s.nudging.on) return;
  const NamelistFile nml(model.config_path);
  auto st = std::make_shared<NudgingState>();
  st->path = s.nudging.directory + "/" + s.nudging.filename + ".nc";
  st->start = anc::parse_date(nml.get_string("time", "calendar_start"));
  st->origin = anc::parse_date(nml.get_string("time", "calendar_origin"));
  st->dt = s.dt;
  st->nlev = s.nudging.num_ref_data_levels;
  // The nudging mesh: with coarse nudging a coarser mesh of the mesh file (get_required_stencil_depth: depth 2, the spectral stencil's
  // extent for the spectral method), with its coordinates and the map to the prime mesh
  st->coarse = s.nudging.coarse;
  if (st->coarse) {
    // The Fortran's map_scalar_intermesh (mesh_mod.F90 2475) stops with "Identical source and target meshes." when the nudging mesh is the prime
    // mesh itself: coarse_nudging needs a coarser mesh (it is not an option; the prime mesh as the nudging mesh is coarse_nudging off)
    if (s.nudging.mesh_name == model.config.base_mesh.prime_mesh_name)
      throw std::runtime_error("nudging: coarse_nudging with the prime mesh as the nudging mesh: Identical source and target meshes. (as the Fortran stops)");
    // The nudging mesh's heights (which the tropopause search reads) follow the surface: the Fortran's setup_orography_alg gives every
    // mesh of the file its own orography. The analytic one is evaluated on the nudging mesh's own coordinates (matched, glob-gal10-nudge-*-coarse-orog);
    // the ancillary one (surface altitude mapped down from the prime mesh) has no Fortran case to check it against, so it stays refused.
    if (s.orog_init_option != "none" && s.orog_init_option != "analytic")
      throw std::runtime_error("nudging: coarse_nudging with orography option '" + s.orog_init_option + "' is not ported (the nudging mesh's heights; only none and analytic are checked)");
    st->level = std::move(model.nudging_level);  // (made before the I/O context closed: gungho_model.cpp)
    if (s.orog_init_option == "analytic") assign_analytic_orography_to(model, st->level->coordinates);
    st->level->map_to_finer = init_mesh_map(model.config, *st->level->meshes.prime, *model.meshes.prime);
    st->meshes = &st->level->meshes;
    st->coords = &st->level->coordinates;
    st->w3 = model.spaces.get_fs(st->meshes->prime, model.k_h, model.k_v, FsKind::W3);
    st->wth = model.spaces.get_fs(st->meshes->prime, model.k_h, model.k_v, FsKind::Wtheta);
    st->height_wth = compute_height(*st->coords, st->wth);
  } else {
    st->meshes = &model.meshes;
    st->coords = &model.coordinates;
    st->w3 = model.fs(FsKind::W3);
    st->wth = model.fs(FsKind::Wtheta);
  }
  const auto wth = st->wth, w3 = st->w3;
  st->theta_ref = Field(wth, "theta_nudging_ref");
  st->u_ref = Field(w3, "u_in_w3_nudging_ref");
  st->v_ref = Field(w3, "v_in_w3_nudging_ref");
  builtins::setval_c(st->theta_ref, 0.0);
  builtins::setval_c(st->u_ref, 0.0);
  builtins::setval_c(st->v_ref, 0.0);
  st->weights_w3 = nudging_weights(s.nudging, w3->nlayers(), true);
  st->weights_wt = nudging_weights(s.nudging, w3->nlayers() + 1, false);

  // The "nudging" time axis (make_nudging_time_axis: not yearly, interpolating, a window of three records, population every
  // second); init_variable_fields: setup, align, read the window and populate at the start date
  anc::Axis& a = st->axis;
  a.name = "nudging_time";
  a.path = st->path;
  a.yearly = false;
  a.population.seconds = 1.0;
  a.fields.push_back({"surface_pressure_nudging_ext_ref", "LNSP", false});
  a.fields.push_back({"temperature_nudging_ext_ref", "T", true});
  a.fields.push_back({"u_nudging_ext_ref", "U", true});
  a.fields.push_back({"v_nudging_ext_ref", "V", true});
  anc::setup_axis(a, st->start, st->origin, anc::file_update_frequency(nml.path(), "nudging", s.dt));
  update_window(model, *st);
  populate(model, *st, st->start);
  model.nudging = st;
}

void nudging_update(Model& model, const int timestep) {
  if (!model.nudging) return;
  NudgingState& st = *model.nudging;
  anc::Axis& a = st.axis;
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
}

void nudging_forcing(Model& model, const Field& dtheta_forcing, const Field& du_forcing, const double time_now) {
  const Settings& s = model.settings;
  const Settings::Nudging& n = s.nudging;
  NudgingState& st = *model.nudging;
  const PhysicsFields& pf = *model.physics;
  const double dt = s.dt;
  const double spinup = spinup_factor(n, time_now);
  std::vector<int32_t> trop;
  if (spinup > 0.0) {
    set_reference_fields(model, st, pf.exner_in_wth);
    trop = trop_level_of(model, st, pf.exner_in_wth);
  }
  const auto time_weight = [&](const double relax_hours) {
    const double relax_time = 3600.0 * relax_hours;
    return relax_time > 0.0 ? dt * spinup / relax_time : 0.0;
  };
  // theta
  {
    const double tw = time_weight(n.relax_time_theta);
    if (tw > 0.0) {
      nudging_alg(model, st, dtheta_forcing, model.theta, st.theta_ref, st.weights_wt, trop, tw);
    } else {
      builtins::setval_c(dtheta_forcing, 0.0);
    }
  }
  // wind
  if (spinup > 0.0) {
    const auto w3 = model.fs(FsKind::W3), wth = model.fs(FsKind::Wtheta);
    const Field du_in_w3(w3, "du_in_w3"), dv_in_w3(w3, "dv_in_w3"), dw_in_wth(wth, "dw_in_wth");
    const auto component = [&](const Field& inc, const Field& in, const Field& ref, const double relax_hours) {
      const double tw = time_weight(relax_hours);
      if (tw > 0.0) {
        nudging_alg(model, st, inc, in, ref, st.weights_w3, trop, tw);
      } else {
        builtins::setval_c(inc, 0.0);
      }
    };
    component(du_in_w3, pf.u_in_w3, st.u_ref, n.relax_time_u);
    component(dv_in_w3, pf.v_in_w3, st.v_ref, n.relax_time_v);
    builtins::setval_c(dw_in_wth, 0.0);
    set_wind(model, du_forcing, du_in_w3, dv_in_w3, dw_in_wth);
  } else {
    builtins::setval_c(du_forcing, 0.0);
  }
}

}  // namespace gungho_model
