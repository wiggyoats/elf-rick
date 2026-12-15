// Nudging towards a reference file: see nudging.hpp.
//
// The Fortran keeps the file's fields (surface_pressure_nudging_ext_ref, temperature_nudging_ext_ref, u_nudging_ext_ref and
// v_nudging_ext_ref: W3 fields on the 2D mesh with 137 values per cell) in its derived fields and fills them on the
// "nudging" time axis; each step external_forcing_alg interpolates them to the model's levels (set_nudging_reference_fields),
// finds the tropopause (set_nudging_trop_level) and relaxes theta and the wind components towards the result (nudging_alg).
#include "apps/gungho_model/nudging.hpp"

#include <algorithm>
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
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "physics/fortran.hpp"
#include "physics/kernels/locate_tropopause.hpp"
#include "science/builtins.hpp"
#include "science/dynamics_kernels.hpp"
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
  Field theta_ref, u_ref, v_ref;              // the reference fields on the model's levels
  std::vector<double> weights_w3, weights_wt;  // get_nudging_weights
  std::vector<double> conv_weights;           // get_convolution_weights: (2 depth + 1)^2 values a cell, the cell's stencil weights first
};

namespace {

double* P(const Field& f) { return f.data().data(); }

// A variable of the file at the model date, from the two records of the window: (levels, time, cells) for a 3D one,
// (time, cells) for a 2D one, into the cell-major arrays of the state
void fill_ext(const Model& model, std::vector<double>& dest, const anc::Variable& v, const anc::Window& w, const int nlev,
              const std::string& what) {
  const Mesh& mesh = *model.meshes.prime;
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

// populate_model_fields of the nudging time axis (the fields in the order they were added to it)
void populate(Model& model, NudgingState& st, const anc::Date& date) {
  const anc::Window w = anc::window_of(st.axis, date, st.origin);
  const Settings::Nudging& n = model.settings.nudging;
  const auto upd = [&](const char* name, const char* variable, std::vector<double>& dest, int nlev) {
    log_event(std::string("Updating ") + name);
    fill_ext(model, dest, anc::read_variable(st.path, variable), w, nlev, variable);
  };
  upd("surface_pressure_nudging_ext_ref", "LNSP", st.lnsp, 0);
  upd("temperature_nudging_ext_ref", "T", st.t, n.num_ref_data_levels);
  upd("u_nudging_ext_ref", "U", st.u, n.num_ref_data_levels);
  upd("v_nudging_ext_ref", "V", st.v, n.num_ref_data_levels);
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

// set_nudging_reference_fields
void set_reference_fields(Model& model, NudgingState& st, const Field& exner_in_wth) {
  const Settings& s = model.settings;
  const auto wth = model.fs(FsKind::Wtheta), w3 = model.fs(FsKind::W3);
  const int nl = w3->nlayers(), nc = w3->ncell(), nlev = st.nlev;
  for (int c = 0; c < nc; ++c) {
    const int bt = wth->dofmap_host(c, 0), b3 = w3->dofmap_host(c, 0);
    const std::size_t i = static_cast<std::size_t>(c) * static_cast<std::size_t>(nlev);
    vert_interp(nl, P(st.theta_ref) + bt, P(st.u_ref) + b3, P(st.v_ref) + b3, st.t.data() + i, st.u.data() + i, st.v.data() + i,
                P(exner_in_wth) + bt, P(model.exner) + b3, st.lnsp[static_cast<std::size_t>(c)], s.p_zero, s.kappa, nlev);
  }
  st.theta_ref.set_dirty();
  st.u_ref.set_dirty();
  st.v_ref.set_dirty();
}

// set_nudging_trop_level: locate_tropopause_alg, then no lower than nudging_min_tropopause_level
std::vector<int32_t> trop_level_of(Model& model, const Field& exner_in_wth) {
  const Settings::Nudging& n = model.settings.nudging;
  const auto wth = model.fs(FsKind::Wtheta), w3 = model.fs(FsKind::W3);
  const int nl = w3->nlayers(), nc = w3->ncell();
  std::vector<int32_t> trop(static_cast<std::size_t>(nc), 0);
  if (n.min_tropopause_level < n.level_taper_top) {
    for (int c = 0; c < nc; ++c) {
      const int32_t map_wth = wth->dofmap_host(c, 0) + 1, map_2d = c + 1;
      physics::locate_tropopause_code(nl, P(model.theta), P(exner_in_wth), P(model.height_wth), trop.data(), 2,
                                      int32_t(model.theta.data().extent(0)), &map_wth, 1, nc, &map_2d);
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
std::vector<double> convolution_weights(Model& model) {
  const Settings::Nudging& n = model.settings.nudging;
  const lfric::Coordinates& cc = model.coordinates;
  if (!model.meshes.prime->is_spherical()) throw std::runtime_error("Spectral nudging only implemented for spherical geometry");
  if (cc.transform.xyz || cc.transform.to_stretch) throw std::runtime_error("nudging: the weights are ported for native spherical coordinates only");
  ops::check_coordinates(cc);
  const int depth = n.spectral_stencil_extent;
  const int ndata = (2 * depth + 1) * (2 * depth + 1);
  const FunctionSpace& wx = cc.chi[0].fs();
  const Mesh& mesh = *model.meshes.prime;
  const int nc = mesh.last_halo_cell(mesh.halo_depth());
  const auto host = [](const Field& g) {
    const auto mm = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), g.data());
    return std::vector<double>(mm.data(), mm.data() + mm.extent(0));
  };
  const std::vector<double> chi1 = host(cc.chi[0]), chi2 = host(cc.chi[1]), chi3 = host(cc.chi[2]), pid = host(cc.panel_id);
  // basis_chi(1, df, 1): the chi basis functions at the nodal point of W3 on the 2D mesh
  const auto fs2d = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W3);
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
  const FunctionSpace& w3 = *model.fs(FsKind::W3);
  const StencilDofmap& st = w3.stencil_region(depth);
  const auto size_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.local_size);
  // the stencil's cells, by local cell number: the dofmap holds the dofs, so find them from the W3 dofmap (one dof a cell)
  std::vector<int> cell_of_dof(static_cast<std::size_t>(w3.undf()), -1);
  for (int c = 0; c < nc; ++c) cell_of_dof[static_cast<std::size_t>(w3.dofmap_host(c, 0))] = c;
  const auto map_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.dofmap);
  const double kmax = n.spectral_kmax, kmin = n.spectral_kmin, sigma = n.spectral_envelope_width;
  const int ncell = w3.ncell();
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
  if (st.conv_weights.empty()) st.conv_weights = convolution_weights(model);
  const FunctionSpace& fs = increment.fs();
  const bool wtheta = fs.kind() == FsKind::Wtheta;
  const int nlayers = fs.nlayers(), nc = fs.ncell();
  const int ndf_3d = wtheta ? 2 : 1;
  const int nl = nlayers - 2 + ndf_3d;
  const int depth = n.spectral_stencil_extent;
  const int ndata = (2 * depth + 1) * (2 * depth + 1);
  const StencilDofmap& stencil = fs.stencil_region(depth);
  const auto size_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), stencil.local_size);
  const auto map_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), stencil.dofmap);
  builtins::setval_c(increment, 0.0);
  ops::exchange_if_dirty(field_diff);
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
  if (model.settings.nudging.method == "newtonian") {
    newtonian_nudging(model, increment, field_in, field_ref, vert_weights, trop, time_weight);
  } else {
    const Field diff(field_ref.fs_ptr(), "coarse_field_diff");
    builtins::X_minus_Y(diff, field_ref, field_in);
    convolution_nudging(model, st, increment, diff, vert_weights, trop, time_weight);
  }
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
  const auto wth = model.fs(FsKind::Wtheta), w3 = model.fs(FsKind::W3);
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
  anc::read_window(a);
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
    anc::read_window(a);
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
    trop = trop_level_of(model, pf.exner_in_wth);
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
