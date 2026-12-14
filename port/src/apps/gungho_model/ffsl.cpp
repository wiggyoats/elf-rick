// See ffsl.hpp.
#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/lam.hpp"
#include "science/dynamics_kernels.hpp"
#include "apps/gungho_model/physics.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/ffsl_horizontal_kernels.hpp"
#include "apps/gungho_model/ffsl_kernels.hpp"
#include "apps/gungho_model/height_continuous_kernel.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"
#include "science/mass_matrix_solver.hpp"
#include "science/idealised.hpp"
#include "science/kernels.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

struct FfslState {
  FfslMeshConstants mesh_constants;
  bool mesh_constants_built = false;
  // Caches keyed by the function space they live on.
  std::map<const void*, Field> detj, dz, rmultiplicity;
  Field detj_ext_shifted;  // get_detj_at_w3_r_tran on the shifted mesh with the extended mesh
  Field dx_at_w2;  // get_dx_at_w2 (prime mesh), for viscosity
  std::map<const void*, std::array<Field, 4>> fourth_dl_dz;
  std::map<const void*, std::array<Field, 6>> third_dl_dz;  // dla 1..3, dlb 1..3
  // get_panel_edge_dist: cells to the nearest panel edge in each direction, or -FAR_AWAY; on 2D W3 (W, E, S, N).
  std::array<lfric::FieldT<int>, 4> panel_edge_fields;
};

namespace {

FfslState& state(Model& model) {
  if (!model.ffsl) model.ffsl = std::make_shared<FfslState>();
  return *model.ffsl;
}

// Port of compute_face_selector: the first cell to reach a face computes it.
void compute_face_selector(const int cell, std::vector<int>& ew, std::vector<int>& ns, std::vector<int>& counter,
                           const FunctionSpace& w3, const FunctionSpace& w2h) {
  const int idx = w3.dofmap_host(cell, 0);
  const int iw = w2h.dofmap_host(cell, face_W), is = w2h.dofmap_host(cell, face_S),
            ie = w2h.dofmap_host(cell, face_E), in = w2h.dofmap_host(cell, face_N);
  const int w_val = counter[iw], s_val = counter[is], e_val = counter[ie], n_val = counter[in];
  if (ew[idx] == 0) {
    if (w_val == 0 && e_val == 0) {
      ew[idx] = 2;
      counter[iw] = 1;
      counter[ie] = 1;
    } else if (w_val == 0 && e_val == 1) {
      ew[idx] = 1;
      counter[iw] = 1;
    } else if (w_val == 1 && e_val == 0) {
      ew[idx] = -1;
      counter[ie] = 1;
    }
  }
  if (ns[idx] == 0) {
    if (s_val == 0 && n_val == 0) {
      ns[idx] = 2;
      counter[is] = 1;
      counter[in] = 1;
    } else if (s_val == 0 && n_val == 1) {
      ns[idx] = 1;
      counter[is] = 1;
    } else if (s_val == 1 && n_val == 0) {
      ns[idx] = -1;
      counter[in] = 1;
    }
  }
}

Kokkos::View<int*> to_view(const std::vector<int>& v, const char* name) {
  Kokkos::View<int*> out(name, v.size());
  auto h = Kokkos::create_mirror_view(out);
  for (std::size_t i = 0; i < v.size(); ++i) h(i) = v[i];
  Kokkos::deep_copy(out, h);
  return out;
}

}  // namespace

// Ports of compute_face_selectors and compute_panel_edge_dists.
const FfslMeshConstants& get_ffsl_mesh_constants(Model& model) {
  FfslState& st = state(model);
  if (st.mesh_constants_built) return st.mesh_constants;
  FfslMeshConstants& c = st.mesh_constants;
  c.w3_2d = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W3);
  c.w2h_2d = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W2H);
  const FunctionSpace &w3 = *c.w3_2d, &w2h = *c.w2h_2d;
  const Mesh& mesh = w3.mesh();
  const int max_halo_depth = mesh.halo_depth();

  // Face selectors: owned cells first, in order, then each halo depth.
  {
    std::vector<int> ew(w3.undf(), 0), ns(w3.undf(), 0), counter(w2h.undf(), 1);
    for (int df = 0; df < w2h.last_dof_annexed(); ++df) counter[df] = 0;
    for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) compute_face_selector(cell, ew, ns, counter, w3, w2h);
    std::fill(counter.begin(), counter.end(), 0);
    for (int df = 0; df < w2h.last_dof_annexed(); ++df) counter[df] = 1;
    for (int depth = 1; depth <= max_halo_depth; ++depth)
      for (int cell = mesh.last_edge_cell(); cell < mesh.last_halo_cell(depth); ++cell)
        compute_face_selector(cell, ew, ns, counter, w3, w2h);
    c.face_selector_ew = to_view(ew, "face_selector_ew");
    c.face_selector_ns = to_view(ns, "face_selector_ns");
  }

  // Panel edge distances (compute_panel_edge_dists: panel_edge_dist_kernel on the owned cells).
  {
    const Field& panel_id = model.coordinates.panel_id;
    if (&panel_id.fs().mesh() != &mesh) throw std::runtime_error("get_ffsl_mesh_constants: panel_id is not on the 2D mesh");
    const int ncells_global = mesh.local_mesh().ncells_global;
    int stencil_extent = max_halo_depth;
    const int ncolumns_1d = static_cast<int>(std::sqrt(static_cast<r_def>(ncells_global) / 6.0));
    if (ncolumns_1d < stencil_extent + 1) {
      log_event("Halo depth " + std::to_string(stencil_extent) + " is too long for this mesh", LogLevel::Warning);
      stencil_extent = ncolumns_1d;
    }
    for (auto& f : st.panel_edge_fields) f = lfric::FieldT<int>(c.w3_2d, "panel_edge_dist");
    psy::invoke(ffsl_k::panel_edge_dist_kernel{}, st.panel_edge_fields, psy::stencil(panel_id, stencil_extent));
    // Kernels read them through stencils from halo cells: the owners' values, exchanged here once to the whole
    // halo (the Fortran leaves it to the first invoke that reads each one).
    for (const auto& f : st.panel_edge_fields) f.halo_exchange(max_halo_depth);
  }
  st.mesh_constants_built = true;
  return c;
}


// ---------------------------------------------------------------------------
// split_transport_utils_mod
// ---------------------------------------------------------------------------

int get_num_split_steps(const int splitting) {
  switch (splitting) {
    case splitting_none: return 1;
    case splitting_strang_vhv: return 3;
    case splitting_hv: return 2;
  }
  throw std::runtime_error("gungho_model port: transport splitting " + std::to_string(splitting) + " is not ported");
}

Direction get_splitting_direction(const int splitting, const int step) {
  if (splitting == splitting_none) return Direction::d3;
  if (splitting == splitting_strang_vhv) return step == 2 ? Direction::h : Direction::v;
  if (splitting == splitting_hv) return step == 1 ? Direction::h : Direction::v;
  throw std::runtime_error("gungho_model port: transport splitting " + std::to_string(splitting) + " is not ported");
}

int get_splitting_fraction(const int splitting, const int step) {
  if (splitting == splitting_strang_vhv) return step == 2 ? 1 : 2;
  return 1;
}

r_def get_splitting_factor(const int splitting, const int step) {
  return 1.0 / static_cast<r_def>(get_splitting_fraction(splitting, step));
}

namespace {

constexpr r_def EPS_R_TRAN = 2.220446049250313e-16;  // epsilon(1.0_r_tran)

// Port of split_w2_field_kernel with face selectors: the horizontal and
// vertical parts of a W2 field.
void split_w2_field_ffsl(Model& model, const Field& uv, const Field& w, const Field& uvw) {
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  psy::invoke(sci_k::split_w2_field_kernel<>{}, uv, w, uvw, psy::read_only(c.face_selector_ew, *c.w3_2d),
              psy::read_only(c.face_selector_ns, *c.w3_2d));
}

}  // namespace

// The horizontal and vertical parts of a W2 field (the transport algorithms' split_w2_field_kernel invoke).
void split_w2_field(Model& model, const Field& uv, const Field& w, const Field& uvw) { split_w2_field_ffsl(model, uv, w, uvw); }

namespace {

// Ports of fv_difference_{z,2d,x,y}_code: the net flux out of each cell.
enum class Difference { z, d2, x, y, d3 };
void fv_difference(const Field& difference, const Field& flux, const Difference which) {
  switch (which) {
    case Difference::z: psy::invoke(ffsl_k::fv_difference_z_kernel{}, difference, flux); break;
    case Difference::d2: psy::invoke(ffsl_k::fv_difference_2d_kernel{}, difference, flux); break;
    case Difference::x: psy::invoke(ffsl_k::fv_difference_x_kernel{}, difference, flux); break;
    case Difference::y: psy::invoke(ffsl_k::fv_difference_y_kernel{}, difference, flux); break;
    case Difference::d3: psy::invoke(ffsl_k::fv_difference_3d_kernel{}, difference, flux); break;
  }
}

// Port of vert_dep_dist_ffsl_code (ffsl_k::vert_dep_dist_ffsl_kernel).
void vert_dep_dist_ffsl(const Field& dep_dist, const Field& frac_flux, const Field& flux, const Field& mass) {
  psy::invoke(ffsl_k::vert_dep_dist_ffsl_kernel{}, dep_dist, frac_flux, flux, mass);
}

}  // namespace

// ---------------------------------------------------------------------------
// Horizontal FFSL departure distances (calc_ffsl_hori_dep_pts on the cubed
// sphere: ffsl_k::hori_dep_dist_ffsl_sphere_kernel)
// ---------------------------------------------------------------------------

// Port of calc_ffsl_hori_dep_pts on the cubed sphere, with capped departure
// points.
void calc_ffsl_hori_dep_pts(Model& model, const Field& dep_dist, const Field& frac_flux, const DepK& dep_lowest_k,
                            const DepK& dep_highest_k, const Field& ref_flux, const Field& mass_x,
                            const Field& mass_y, const int stencil_extent) {
  if (model.settings.transport.departure_horizontal_limit != "cap")
    throw std::runtime_error("gungho_model port: only capped horizontal departure points are ported");
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  if (stencil_extent > ffsl_k::ffsl_xy_me) throw std::runtime_error("calc_ffsl_hori_dep_pts: stencil too wide");
  if (ref_flux.fs().nlayers() > ffsl_k::ffsl_xy_maxl) throw std::runtime_error("calc_ffsl_hori_dep_pts: too many layers");
  const lfric::FieldT<int> error_flag(c.w3_2d, "error_flag");
  const int ndep = dep_lowest_k.fs().ndata();
  const bool cap_dep_points = true;
  builtins::setval_c(frac_flux, 0.0);
  builtins::setval_c(dep_dist, 0.0);
  builtins::int_setval_c(error_flag, 0);
  builtins::int_setval_c(dep_lowest_k, 0);
  builtins::int_setval_c(dep_highest_k, -1);
  psy::invoke(ffsl_k::hori_dep_dist_ffsl_sphere_kernel{}, dep_dist, frac_flux, ref_flux,
              psy::stencil(mass_x, stencil_extent), psy::stencil(mass_y, stencil_extent), dep_lowest_k, dep_highest_k,
              model.coordinates.panel_id, state(model).panel_edge_fields,
              psy::read_only(c.face_selector_ew, *c.w3_2d), psy::read_only(c.face_selector_ns, *c.w3_2d), error_flag,
              ndep, cap_dep_points);
}

// ---------------------------------------------------------------------------
// Fields on the prime or shifted mesh
// ---------------------------------------------------------------------------

std::shared_ptr<const FunctionSpace> mesh_fs(Model& model, const int m, const FsKind kind) {
  if (m == 0) return model.fs(kind);
  if (!model.shifted) throw std::runtime_error("gungho_model port: the shifted mesh has not been built");
  return model.spaces.get_fs(model.shifted->meshes.prime, 0, 0, kind);
}

// get_detj_at_w3 on either mesh.
const Field& mesh_detj_fv(Model& model, const int m) {
  if (m == 0) return get_mm_w3_diag(model);
  Field& detj = state(model).detj[model.shifted.get()];
  if (!detj.is_initialised()) {
    detj = Field(mesh_fs(model, 1, FsKind::W3), "detj_at_w3_shifted");
    builtins::setval_c(detj, 0.0);
    ops::mm_diagonal(detj, model.shifted->constants->mass_matrix(FsKind::W3));
  }
  return detj;
}

// get_detj_at_w3_r_tran: as get_detj_at_w3_fv, but with the extended mesh det J from the extended coordinates.
const Field& mesh_detj(Model& model, const int m) {
  if (m == 0) return get_detj_at_w3(model);
  if (model.settings.transport.panel_edge_treatment != "extended_mesh") return mesh_detj_fv(model, 1);
  Field& detj = state(model).detj_ext_shifted;
  if (!detj.is_initialised())
    detj = compute_detj_at_w3_extended(model.shifted->coordinates, mesh_fs(model, 1, FsKind::W3));
  return detj;
}

bool on_shifted_mesh(Model& model, const Field& f) {
  return model.shifted && &f.fs().mesh() == model.shifted->meshes.prime.get();
}

namespace {

// Port of shift_mass_w3_kernel: the mass of each shifted cell, half of each
// prime cell it overlaps.
void shift_mass_w3(const Field& mass_shifted, const Field& mass_prime) {
  psy::invoke(ffsl_k::shift_mass_w3_kernel{}, mass_shifted, mass_prime);
}

// Ports of consist_w2v_to_sh_w2v and consist_w2h_to_sh_w2h: a prime-mesh
// flux on the shifted mesh's faces.
void consist_w2_to_sh(Model& model, const Field& sh, const Field& prime) {
  if (prime.fs().kind() == FsKind::W2V) {
    psy::invoke(ffsl_k::consist_w2v_to_sh_w2v_kernel{}, sh, prime);
  } else {
    builtins::setval_c(sh, 0.0);
    const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
    const auto face_selector_ew = psy::read_only(c.face_selector_ew, *c.w3_2d);
    const auto face_selector_ns = psy::read_only(c.face_selector_ns, *c.w3_2d);
    if (prime.fs().kind() == FsKind::W2)
      psy::invoke(ffsl_k::consist_w2_to_sh_w2_kernel{}, sh, prime, face_selector_ew, face_selector_ns);
    else
      psy::invoke(ffsl_k::consist_w2h_to_sh_w2h_kernel{}, sh, prime, face_selector_ew, face_selector_ns);
  }
}

std::string step_label(const std::string& name, const char* what, const int step) {
  char buf[16];
  std::snprintf(buf, sizeof buf, "%8d", step);
  return name + " " + what + ", step " + buf;
}

constexpr r_def EPS_R_TRAN_PRE = 2.220446049250313e-16;

}  // namespace

// ---------------------------------------------------------------------------
// flux_precomputations_type
// ---------------------------------------------------------------------------

void FluxPrecomputations::reset(Model& model, const int splitting, const int num_substeps, const int num_steps,
                                const std::string& name) {
  model_ = &model;
  reset_unity_ = false;
  splitting_ = splitting;
  num_substeps_ = num_substeps;
  num_steps_ = num_steps;
  name_ = name;
  for (int m = 0; m < 2; ++m) {
    steps_[m].assign(num_steps_, Step{});
    ref_masses_[m].assign(num_steps_ + 1, Field());
    ref_fields_[m].assign(num_steps_ + 1, Field());
  }
}

void FluxPrecomputations::initialise_unity(Model& model, const int splitting, const int num_substeps,
                                           const Field& flux, const bool reset_unity) {
  const int num_split_steps = get_num_split_steps(splitting);
  reset(model, splitting, num_substeps, num_split_steps, reset_unity ? "reset_unity" : "unity");  // a flux is given: one substep's worth
  reset_unity_ = reset_unity;
  max_extent_computed_ = false;
  ref_fields_[0][0] = Field(model.fs(FsKind::W3), "ref_field");
  builtins::setval_c(ref_fields_[0][0], 1.0);
  ref_masses_[0][0] = Field(model.fs(FsKind::W3), "ref_mass");
  builtins::X_times_Y(ref_masses_[0][0], get_detj_at_w3(model), ref_fields_[0][0]);

  const Field flux_hori(model.fs(FsKind::W2H), "flux_hori"), flux_vert(model.fs(FsKind::W2V), "flux_vert");
  if (splitting != splitting_none) split_w2_field_ffsl(model, flux_hori, flux_vert, flux);
  for (int j = 1; j <= num_split_steps; ++j) {
    const r_def factor = get_splitting_factor(splitting, j) / static_cast<r_def>(num_substeps);
    Step& st = steps_[0][j - 1];
    switch (get_splitting_direction(splitting, j)) {
      case Direction::d3:
        st.ref_flux = Field(model.fs(FsKind::W2), "ref_flux");
        builtins::a_times_X(st.ref_flux, factor, flux);
        break;
      case Direction::h:
        st.ref_flux = Field(model.fs(FsKind::W2H), "ref_flux");
        builtins::a_times_X(st.ref_flux, factor, flux_hori);
        break;
      case Direction::v:
        st.ref_flux = Field(model.fs(FsKind::W2V), "ref_flux");
        builtins::a_times_X(st.ref_flux, factor, flux_vert);
        break;
    }
  }
  initialised_ = true;
}

void FluxPrecomputations::initialise_unity_steps(Model& model, const int splitting, const int num_substeps,
                                                 const std::vector<Field>& fluxes) {
  reset(model, splitting, num_substeps, get_num_split_steps(splitting) * num_substeps, "unity");
  max_extent_computed_ = false;
  ref_fields_[0][0] = Field(model.fs(FsKind::W3), "ref_field");
  builtins::setval_c(ref_fields_[0][0], 1.0);
  ref_masses_[0][0] = Field(model.fs(FsKind::W3), "ref_mass");
  builtins::X_times_Y(ref_masses_[0][0], get_detj_at_w3(model), ref_fields_[0][0]);
  initialised_ = true;
  for (int step = 1; step <= static_cast<int>(fluxes.size()); ++step) initialise_step(step, fluxes[step - 1]);
}

void FluxPrecomputations::initialise_tracer(Model& model, const int splitting, const int num_substeps,
                                            const Field& ref_field, const int max_courant_num) {
  reset(model, splitting, num_substeps, get_num_split_steps(splitting) * num_substeps, "tracer");
  if (max_courant_num >= 0) {
    // max_courant_num given: the stencil extent is known from the start.
    max_extent_ = std::min({model.meshes.prime->halo_depth(), model.settings.transport.dep_pt_stencil_extent,
                            max_courant_num});
    max_extent_computed_ = true;
  } else {
    max_extent_computed_ = false;
  }
  ref_fields_[0][0] = Field(model.fs(FsKind::W3), "ref_field");
  builtins::setval_X(ref_fields_[0][0], ref_field);
  ref_masses_[0][0] = Field(model.fs(FsKind::W3), "ref_mass");
  builtins::X_times_Y(ref_masses_[0][0], get_detj_at_w3(model), ref_fields_[0][0]);
  initialised_ = true;
}

void FluxPrecomputations::initialise_tracer_flux(Model& model, const int splitting, const int num_substeps,
                                                 const Field& ref_field, const Field& flux) {
  if (!model.settings.transport.share_stencil_extent)
    throw std::runtime_error("gungho_model port: share_stencil_extent = false is not ported");
  const int num_split_steps = get_num_split_steps(splitting);
  reset(model, splitting, num_substeps, num_split_steps * num_substeps, "tracer");
  max_extent_computed_ = false;
  ref_fields_[0][0] = Field(model.fs(FsKind::W3), "ref_field");
  builtins::setval_X(ref_fields_[0][0], ref_field);
  ref_masses_[0][0] = Field(model.fs(FsKind::W3), "ref_mass");
  builtins::X_times_Y(ref_masses_[0][0], get_detj_at_w3(model), ref_fields_[0][0]);
  set_total_ref_flux(flux);
  const Field flux_hori(model.fs(FsKind::W2H), "flux_hori"), flux_vert(model.fs(FsKind::W2V), "flux_vert");
  if (splitting != splitting_none) split_w2_field_ffsl(model, flux_hori, flux_vert, flux);
  for (int i = 1; i <= num_substeps; ++i)
    for (int j = 1; j <= num_split_steps; ++j) {
      const r_def factor = get_splitting_factor(splitting, j) / static_cast<r_def>(num_substeps);
      Step& st = steps_[0][(i - 1) * num_split_steps + j - 1];
      switch (get_splitting_direction(splitting, j)) {
        case Direction::d3:
          st.ref_flux = Field(model.fs(FsKind::W2), "ref_flux");
          builtins::a_times_X(st.ref_flux, factor, flux);
          break;
        case Direction::h:
          st.ref_flux = Field(model.fs(FsKind::W2H), "ref_flux");
          builtins::a_times_X(st.ref_flux, factor, flux_hori);
          break;
        case Direction::v:
          st.ref_flux = Field(model.fs(FsKind::W2V), "ref_flux");
          builtins::a_times_X(st.ref_flux, factor, flux_vert);
          break;
      }
    }
  initialised_ = true;
}

void FluxPrecomputations::set_total_ref_flux(const Field& flux) {
  if (!total_ref_flux_.is_initialised()) total_ref_flux_ = Field(flux.fs_ptr(), "total_ref_flux");
  builtins::setval_X(total_ref_flux_, flux);
}

void FfslTransport::initialise_flux_precomputations(const Field& ref_flux) {
  if (tracer.is_initialised())
    throw std::runtime_error("Trying to initialise flux_precomputations but it is already initialised");
  tracer.initialise_tracer_flux(model, reference_splitting, num_substeps, ref_field, ref_flux);
  if (!tracer.check_all_reference_field())
    throw std::runtime_error("gungho_model port: recovering from unsafe reference fields is not ported");
}

void FluxPrecomputations::initialise_step(const int step, const Field& flux) {
  Step& st = steps_[0].at(step - 1);
  st.ref_flux = Field(flux.fs_ptr(), "ref_flux");
  builtins::setval_X(st.ref_flux, flux);
}

const Field& FluxPrecomputations::ref_flux(const int step, const int m) {
  Field& f = steps_[m][step_index(step)].ref_flux;
  if (!f.is_initialised() && m == 1) {
    const Field& prime = steps_[0][step_index(step)].ref_flux;
    if (!prime.is_initialised())
      throw std::runtime_error("FluxPrecomputations: prime reference flux for step " + std::to_string(step) + " not set");
    f = Field(mesh_fs(*model_, 1, prime.fs().kind()), "ref_flux_shifted");
    consist_w2_to_sh(*model_, f, prime);
  }
  if (!f.is_initialised())
    throw std::runtime_error("FluxPrecomputations: reference flux for step " + std::to_string(step) + " not set");
  return f;
}

const Field& FluxPrecomputations::ref_mass(const int step, const int m) {
  Field& rm = ref_masses_[m].at(step - 1);
  if (!rm.is_initialised()) {
    Model& model = *model_;
    rm = Field(mesh_fs(model, m, FsKind::W3), "ref_mass");
    if (step > 1) {
      const Field& prev = ref_mass(reset_unity_ ? 1 : step - 1, m);
      const Field& flux = ref_flux(step - 1, m);
      const Field increment(mesh_fs(model, m, FsKind::W3), "increment");
      switch (flux.fs().kind()) {
        case FsKind::W2H: fv_difference(increment, flux, Difference::d2); break;
        case FsKind::W2V: fv_difference(increment, flux, Difference::z); break;
        default: {
          fv_difference(increment, flux, Difference::d3);
          const int c = trdump_call("fv_difference_3d");
          trdump("fv_difference_3d", c, "in", "ref_flux_data", flux);
          trdump("fv_difference_3d", c, "out", "increment_data", increment);
          break;
        }
      }
      builtins::X_minus_Y(rm, prev, increment);
      const auto& l = model.settings.lam;
      if (l.on && l.onion &&
          (l.transport_overwrite_freq != "final" || step == num_steps_ + 1))
        overwrite_blending_zone(model, rm, l.transport_overwrite_freq == "final" ? ref_mass(1, m) : prev,
                                l.transport_boundary_depth);
    } else if (ref_fields_[m][0].is_initialised()) {
      builtins::X_times_Y(rm, ref_fields_[m][0], mesh_detj(model, m));
    } else if (m == 1) {
      shift_mass_w3(rm, ref_mass(step, 0));
    }
    if (name_ == "tracer") {
      r_def fmin, fmax;
      builtins::field_min_max(rm, fmin, fmax);
      if (fmin < EPS_R_TRAN_PRE)
        throw std::runtime_error("The transport scheme has a detected negative or tiny value in the transport reference field");
    }
  }
  return rm;
}

const Field& FluxPrecomputations::ref_field(const int step, const int m) {
  Field& rf = ref_fields_[m].at(step - 1);
  if (!rf.is_initialised()) {
    const Field& rm = ref_mass(step, m);
    rf = Field(rm.fs_ptr(), "ref_field");
    builtins::X_divideby_Y(rf, rm, mesh_detj(*model_, m));
  }
  return rf;
}

bool FluxPrecomputations::check_all_reference_field() {
  bool safe = true;
  for (int step = 1; step <= num_steps_ - 1; ++step) {
    r_def fmin, fmax;
    builtins::field_min_max(ref_mass(step + 1), fmin, fmax);
    if (fmin < EPS_R_TRAN_PRE) {
      safe = false;
      break;
    }
    const int step_of_substep = (step - 1) % get_num_split_steps(splitting_) + 1;
    if (get_splitting_direction(splitting_, step_of_substep) == Direction::h) {
      builtins::field_min_max(ref_mass_x(step), fmin, fmax);
      if (fmin < EPS_R_TRAN_PRE) {
        safe = false;
        break;
      }
      builtins::field_min_max(ref_mass_y(step), fmin, fmax);
      if (fmin < EPS_R_TRAN_PRE) {
        safe = false;
        break;
      }
    }
  }
  if (safe)
    log_event("All reference fields are safe, no negative values found", LogLevel::Debug);
  else
    log_event("Negative values found in reference fields, departure point calculations will fail without taking "
              "further action",
              LogLevel::Warning);
  return safe;
}

void FluxPrecomputations::compute_ref_mass_x_and_y(const int step, const int m) {
  Model& model = *model_;
  Step& st = steps_[m][step_index(step)];
  if (get_splitting_direction(splitting_, (step - 1) % get_num_split_steps(splitting_) + 1) != Direction::h)
    throw std::runtime_error("compute_ref_mass_x_and_y: not a horizontal step");
  const Field& prev = reset_unity_ ? mesh_detj(model, m) : ref_mass(step_index(step) + 1, m);
  const Field& flux = ref_flux(step, m);
  const auto w3 = mesh_fs(model, m, FsKind::W3);
  st.ref_mass_x = Field(w3, "ref_mass_x");
  st.ref_mass_y = Field(w3, "ref_mass_y");
  const Field increment_x(w3), increment_y(w3);
  fv_difference(increment_x, flux, Difference::x);
  builtins::X_minus_Y(st.ref_mass_x, prev, increment_x);
  fv_difference(increment_y, flux, Difference::y);
  builtins::X_minus_Y(st.ref_mass_y, prev, increment_y);
  // transport_overwrite_freq 'all': the blending zone takes the previous mass's values. (The Fortran indexes the
  // overwritten fields with step rather than step_idx; the same while step <= num_steps.)
  const auto& l = model.settings.lam;
  if (l.on && l.onion && l.transport_overwrite_freq == "all") {
    overwrite_blending_zone(model, st.ref_mass_x, prev, l.transport_boundary_depth);
    overwrite_blending_zone(model, st.ref_mass_y, prev, l.transport_boundary_depth);
  }
}

const Field& FluxPrecomputations::ref_mass_x(const int step, const int m) {
  if (!steps_[m][step_index(step)].ref_mass_x.is_initialised()) compute_ref_mass_x_and_y(step, m);
  return steps_[m][step_index(step)].ref_mass_x;
}
const Field& FluxPrecomputations::ref_mass_y(const int step, const int m) {
  if (!steps_[m][step_index(step)].ref_mass_y.is_initialised()) compute_ref_mass_x_and_y(step, m);
  return steps_[m][step_index(step)].ref_mass_y;
}

int FluxPrecomputations::max_stencil_extent() const {
  if (max_extent_computed_) return max_extent_;
  return std::min(model_->meshes.prime->halo_depth(), model_->settings.transport.dep_pt_stencil_extent);
}

void FluxPrecomputations::compute_dep_dist_inner(const int step, const int m) {
  Model& model = *model_;
  Step& st = steps_[m][step_index(step)];
  const Direction direction = get_splitting_direction(splitting_, (step - 1) % get_num_split_steps(splitting_) + 1);
  const Field& mass = reset_unity_ ? mesh_detj(model, m) : ref_mass(step_index(step) + 1, m);
  const Field& flux = ref_flux(step, m);
  st.dep_dist = Field(flux.fs_ptr(), "dep_dist");
  st.frac_flux = Field(flux.fs_ptr(), "frac_flux");
  if (direction == Direction::v) {
    vert_dep_dist_ffsl(st.dep_dist, st.frac_flux, flux, mass);
  } else {
    const int extent = max_stencil_extent();
    const int ndata = 2 * extent + 1;
    const auto depk_fs = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W2H, ndata, true);
    st.dep_lowest_k = DepK(depk_fs, "dep_lowest_k");
    st.dep_highest_k = DepK(depk_fs, "dep_highest_k");
    calc_ffsl_hori_dep_pts(model, st.dep_dist, st.frac_flux, st.dep_lowest_k, st.dep_highest_k, flux, mass, mass,
                           extent);
  }
  log_field_minmax(LogLevel::Debug,
                   step_label(name_, direction == Direction::h ? "dep_dist_xy_inner" : "dep_dist_z", step),
                   st.dep_dist);
}

void FluxPrecomputations::compute_dep_dist_outer(const int step, const int m) {
  Model& model = *model_;
  Step& st = steps_[m][step_index(step)];
  const Field& flux = ref_flux(step, m);
  const Field& mass_x = ref_mass_x(step, m);
  const Field& mass_y = ref_mass_y(step, m);
  st.dep_dist_outer = Field(flux.fs_ptr(), "dep_dist_outer");
  st.frac_flux_outer = Field(flux.fs_ptr(), "frac_flux_outer");
  const int extent = max_stencil_extent();
  const int ndata = 2 * extent + 1;
  const auto depk_fs = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W2H, ndata, true);
  st.dep_lowest_k_outer = DepK(depk_fs, "dep_lowest_k");
  st.dep_highest_k_outer = DepK(depk_fs, "dep_highest_k");
  calc_ffsl_hori_dep_pts(model, st.dep_dist_outer, st.frac_flux_outer, st.dep_lowest_k_outer,
                         st.dep_highest_k_outer, flux, mass_y, mass_x, extent);
  log_field_minmax(LogLevel::Debug, step_label(name_, "dep_dist_xy_outer", step), st.dep_dist_outer);
}

const Field& FluxPrecomputations::dep_dist(const int step, const bool outer, const int m) {
  Step& st = steps_[m][step_index(step)];
  if (outer && !st.dep_dist_outer.is_initialised()) compute_dep_dist_outer(step, m);
  if (!outer && !st.dep_dist.is_initialised()) compute_dep_dist_inner(step, m);
  return outer ? st.dep_dist_outer : st.dep_dist;
}
const Field& FluxPrecomputations::frac_flux(const int step, const bool outer, const int m) {
  dep_dist(step, outer, m);
  Step& st = steps_[m][step_index(step)];
  return outer ? st.frac_flux_outer : st.frac_flux;
}
const DepK& FluxPrecomputations::dep_lowest_k(const int step, const bool outer, const int m) {
  dep_dist(step, outer, m);
  Step& st = steps_[m][step_index(step)];
  return outer ? st.dep_lowest_k_outer : st.dep_lowest_k;
}
const DepK& FluxPrecomputations::dep_highest_k(const int step, const bool outer, const int m) {
  dep_dist(step, outer, m);
  Step& st = steps_[m][step_index(step)];
  return outer ? st.dep_highest_k_outer : st.dep_highest_k;
}

int FluxPrecomputations::dep_stencil_extent(const int step, const bool outer, const int m) {
  Step& st = steps_[m][step_index(step)];
  bool& computed = outer ? st.extent_computed_outer : st.extent_computed;
  int& extent = outer ? st.extent_outer : st.extent;
  if (computed) return extent;
  const bool share = model_->settings.transport.share_stencil_extent;
  if (max_extent_computed_ && share) {
    extent = max_extent_;
  } else {
    const Field& dep = dep_dist(step, outer, m);
    r_def dmin, dmax;
    builtins::field_min_max(dep, dmin, dmax);
    dmax = std::max(std::fabs(dmax), std::fabs(dmin));
    extent = static_cast<int>(std::ceil(dmax));
    extent = std::max(std::min(extent, model_->settings.transport.dep_pt_stencil_extent), 1);
    if (!max_extent_computed_ && share) {
      max_extent_ = extent;
      max_extent_computed_ = true;
    }
  }
  computed = true;
  return extent;
}

void FluxPrecomputations::log_courant() {
  if (!Logger::instance().at_level(LogLevel::Info)) return;
  bool hori_found = false, vert_found = false;
  r_def max_courant_hori = 0.0, max_courant_vert = 0.0;
  for (int step = 1; step <= num_steps_; ++step) {
    const int step_of_substep = (step - 1) % get_num_split_steps(splitting_) + 1;
    const Direction direction = get_splitting_direction(splitting_, step_of_substep);
    const bool want = (direction == Direction::h && !hori_found) || (direction == Direction::v && !vert_found);
    if (!want || direction == Direction::d3) continue;
    const int frac = get_splitting_fraction(splitting_, step_of_substep);
    r_def dmin, dmax;
    builtins::field_min_max(dep_dist(step), dmin, dmax);
    const r_def courant = std::max(std::fabs(dmin), std::fabs(dmax)) * static_cast<r_def>(frac * num_substeps_);
    if (direction == Direction::h) {
      max_courant_hori = courant;
      hori_found = true;
    } else {
      max_courant_vert = courant;
      vert_found = true;
    }
  }
  log_event("Transport: max horizontal FFSL Courant " + fortran_e(max_courant_hori, 16, 8));
  log_event("Transport: max vertical FFSL Courant " + fortran_e(max_courant_vert, 16, 8));
}

// ---------------------------------------------------------------------------
// Vertical FFSL (ffsl_vert_alg_mod) and its constants
// ---------------------------------------------------------------------------

namespace {

// Port of get_height_fv for W2 (height_continuous_code, native
// coordinates): each face's height is the multiplicity-weighted sum of the
// heights its cells give it.
Field height_continuous_w2(const Coordinates& c, const std::shared_ptr<const FunctionSpace>& w2) {
  // A planar mesh takes the same branch as native coordinates (height = chi_3).
  if (c.transform.xyz && w2->mesh().is_spherical())
    throw std::runtime_error("height_continuous_w2: spherical xyz coordinates are not ported");
  const Field height(w2, "height_w2"), mult(w2, "multiplicity"), ones(w2, "ones"), rmult(w2, "rmultiplicity");
  builtins::setval_c(height, 0.0);
  builtins::setval_c(mult, 0.0);
  builtins::setval_c(ones, 1.0);
  psy::invoke(kernels::multiplicity_kernel{}, mult);
  builtins::X_divideby_Y(rmult, ones, mult);
  psy::invoke(init::height_continuous_kernel{}, height, c.chi, rmult,
              w2->mesh().is_spherical() ? init::geometry_spherical : init::geometry_planar,
              c.transform.xyz ? init::coord_system_xyz : init::coord_system_native, c.transform.scaled_radius);
  return height;
}

// Port of get_dz_w3: the depth of each cell, from the heights of its faces.
const Field& get_dz_w3(Model& model, const int m = 0) {
  Field& dz = state(model).dz[mesh_fs(model, m, FsKind::W3).get()];
  if (!dz.is_initialised()) {
    const Field height_w2 = height_continuous_w2(m == 0 ? model.coordinates : model.shifted->coordinates,
                                                 mesh_fs(model, m, FsKind::W2));
    dz = Field(mesh_fs(model, m, FsKind::W3), "dz_w3");
    psy::invoke(ffsl_k::get_dz_w3_kernel{}, dz, height_w2);
  }
  return dz;
}

// Port of get_fourth_dl_dz (ffsl_fourth_dldz_code).
const std::array<Field, 4>& get_fourth_dl_dz(Model& model, const int m = 0) {
  std::array<Field, 4>& dl = state(model).fourth_dl_dz[mesh_fs(model, m, FsKind::W3).get()];
  if (!dl[0].is_initialised()) {
    const Field& dz = get_dz_w3(model, m);
    for (Field& f : dl) f = Field(mesh_fs(model, m, FsKind::W2V), "fourth_dl_dz");
    psy::invoke(ffsl_k::ffsl_fourth_dldz_kernel{}, dl, dz);
  }
  return dl;
}

using ffsl_k::monotonic_edge_1;
using ffsl_k::subgrid_quadratic_recon;

// Port of ffsl_flux_z_ppm_code.
void ffsl_flux_z_ppm(const Field& flux, const Field& frac_wind, const Field& dep_dist, const Field& field,
                     const std::array<Field, 4>& dl_dz, const Field& dz, const Field& detj, const r_def dt,
                     const int monotone, const r_def min_val, const bool log_space) {
  const int nlayers = field.fs().nlayers();
  if (nlayers + 1 > ffsl_k::ffsl_flux_z_ppm_kernel::max_layers || nlayers < 4)
    throw std::runtime_error("ffsl_flux_z_ppm: unsupported number of layers");
  psy::invoke(ffsl_k::ffsl_flux_z_ppm_kernel{}, flux, frac_wind, dep_dist, field, dl_dz, dz, detj, dt, monotone,
              min_val, log_space);
}


// Ports of get_third_dla_dz and get_third_dlb_dz (ffsl_third_dldz_code).
struct ThirdDlDz {
  std::array<Field, 3> dla, dlb;
};
ThirdDlDz get_third_dl_dz(Model& model) {
  ThirdDlDz t;
  std::array<Field, 6>& store = state(model).third_dl_dz[model.fs(FsKind::W3).get()];
  if (!store[0].is_initialised()) {
    const Field& dz = get_dz_w3(model);
    for (int i = 0; i < 3; ++i) {
      t.dla[i] = Field(model.fs(FsKind::W3), "third_dla_dz");
      t.dlb[i] = Field(model.fs(FsKind::W3), "third_dlb_dz");
    }
    psy::invoke(ffsl_k::ffsl_third_dldz_kernel{}, t.dla, t.dlb, dz);
    for (int i = 0; i < 3; ++i) {
      store[i] = t.dla[i];
      store[3 + i] = t.dlb[i];
    }
  }
  for (int i = 0; i < 3; ++i) {
    t.dla[i] = store[i];
    t.dlb[i] = store[3 + i];
  }
  return t;
}

// Port of ffsl_flux_z_nirvana_code.
void ffsl_flux_z_nirvana(const Field& flux, const Field& frac_wind, const Field& dep_dist, const Field& field,
                         const ThirdDlDz& dl, const Field& dz, const Field& detj, const r_def dt, const int monotone,
                         const r_def min_val, const bool log_space, const int monotone_above) {
  const int nlayers = field.fs().nlayers();
  if (nlayers + 1 > ffsl_k::ffsl_flux_z_nirvana_kernel::max_layers || nlayers < 3)
    throw std::runtime_error("ffsl_flux_z_nirvana: unsupported number of layers");
  psy::invoke(ffsl_k::ffsl_flux_z_nirvana_kernel{}, flux, frac_wind, dep_dist, field, dl.dla, dl.dlb, dz, detj, dt,
              monotone, min_val, log_space, monotone_above);
}

// Port of swift_inner_update_kernel: field_np1 = (field_n m_n - dt inc) / m_np1.
void swift_inner_update(const Field& field_np1, const Field& field_n, const Field& mass_np1, const Field& mass_n,
                        const Field& increment, const r_def dt) {
  psy::invoke(ffsl_k::swift_inner_update_kernel{}, field_np1, field_n, mass_np1, mass_n, increment, dt);
}

}  // namespace


// ---------------------------------------------------------------------------
// Horizontal FFSL flux with special panel-edge treatment
// (ffsl_k::ffsl_flux_xy_special_edge_kernel) for order 1 (Nirvana)
// ---------------------------------------------------------------------------

namespace {

// Port of the invoke of ffsl_flux_xy_special_edge_kernel_type in ffsl_hori_alg_mod, for order 1 with high-order
// edges. The x direction uses field_x and mass_x; the y direction field_y and mass_y.
void ffsl_flux_xy_special_edge(Model& model, const Field& flux, const Field& field_x, const Field& mass_x,
                               const Field& field_y, const Field& mass_y, const Field& dep_dist,
                               const Field& frac_dry_flux, const DepK& dep_lowest_k, const DepK& dep_highest_k,
                               const int stencil_extent, const int dep_stencil_extent, const int monotone,
                               const int edge_monotone, const r_def min_val, const r_def dt) {
  const NamelistTransport& t = model.settings.transport;
  if (!t.panel_edge_high_order) throw std::runtime_error("gungho_model port: panel_edge_high_order = false is not ported");
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  if (stencil_extent > ffsl_k::ffsl_xy_me) throw std::runtime_error("ffsl_flux_xy_special_edge: stencil too wide");
  if (flux.fs().nlayers() > ffsl_k::ffsl_xy_maxl) throw std::runtime_error("ffsl_flux_xy_special_edge: too many layers");
  const auto& ped = state(model).panel_edge_fields;
  const std::array<lfric::FieldT<int>, 2> panel_edge_dist_x = {ped[ped_W], ped[ped_E]};  // panel_edge_dist(1:2)
  const std::array<lfric::FieldT<int>, 2> panel_edge_dist_y = {ped[ped_S], ped[ped_N]};  // panel_edge_dist(3:4)
  const int ndep = dep_lowest_k.fs().ndata();
  const int order = 1;
  builtins::setval_c(flux, 0.0);
  psy::invoke(ffsl_k::ffsl_flux_xy_special_edge_kernel{}, flux, psy::stencil(field_x, stencil_extent),
              psy::stencil(mass_x, dep_stencil_extent), psy::stencil(field_y, stencil_extent),
              psy::stencil(mass_y, dep_stencil_extent), dep_dist, frac_dry_flux, dep_lowest_k, dep_highest_k,
              model.coordinates.panel_id, psy::stencil(panel_edge_dist_x, stencil_extent),
              psy::stencil(panel_edge_dist_y, stencil_extent), psy::read_only(c.face_selector_ew, *c.w3_2d),
              psy::read_only(c.face_selector_ns, *c.w3_2d), t.panel_edge_high_order, order, monotone, edge_monotone,
              min_val, ndep, dt);
}

// Port of swift_outer_update_kernel.
void swift_outer_update(const Field& field_np1, const Field& field_x, const Field& field_y, const Field& mass_np1,
                        const Field& mass_x, const Field& mass_y, const Field& inc_x, const Field& inc_y,
                        const r_def dt) {
  psy::invoke(ffsl_k::swift_outer_update_kernel{}, field_np1, field_x, mass_x, field_y, mass_y, dt, inc_x, inc_y,
              mass_np1);
}

}  // namespace

// ---------------------------------------------------------------------------
// The transport controller's precomputations and the split transport driver
// ---------------------------------------------------------------------------


namespace {

// Port of watkins_code: in each column, the vertical flux of the first
// V-H-V half step, adjusted from half the total so that no intermediate
// Lipschitz number exceeds a threshold where it can be avoided.
int watkins(Model& model, const Field& first_v_wind, const Field& lipschitz_max, const Field& wind, const r_def dt,
            const Field& detj) {
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  const lfric::FieldT<int> failures(c.w3_2d, "watkins_failures");
  // The port implements num_substeps = 1 only.
  psy::invoke(ffsl_k::watkins_kernel{}, first_v_wind, lipschitz_max, failures, wind, dt, detj, 1);
  const auto failure_flags = failures.data();
  int failed = 0;
  Kokkos::parallel_reduce(
      "watkins_failures", failure_flags.extent(0),
      KOKKOS_LAMBDA(const int i, int& m) { m = failure_flags(i) > m ? failure_flags(i) : m; }, Kokkos::Max<int>(failed));
  return failed;
}

}  // namespace

void FfslTransport::initialise_watkins() {
  const NamelistTransport& t = model.settings.transport;
  if (reference_splitting != splitting_strang_vhv)
    throw std::runtime_error("The adjust_vhv option can only be used with the V-H-V Strang splitting");
  const Field wind_flux(transporting_wind.fs_ptr(), "wind_flux");
  const Field hori(model.fs(FsKind::W2H), "hori_wind_flux"), vert(model.fs(FsKind::W2V), "vert_wind_flux");
  const Field step_1(model.fs(FsKind::W2V), "step_1_wind_flux"), step_3(model.fs(FsKind::W2V), "step_3_wind_flux");
  const Field lipschitz_max(get_ffsl_mesh_constants(model).w3_2d, "lipschitz_max_field");
  builtins::setval_c(hori, 0.0);
  builtins::setval_c(vert, 0.0);
  builtins::a_times_X(wind_flux, dt_substep, transporting_wind);
  split_w2_field_ffsl(model, hori, vert, wind_flux);
  const int watkins_fail = watkins(model, step_1, lipschitz_max, wind_flux, 1.0, get_detj_at_w3(model));
  if (watkins_fail > 0 && t.substep_transport == "adaptive")
    throw std::runtime_error("gungho_model port: the Watkins algorithm failed; adaptive splitting and substepping are not ported");
  builtins::X_minus_Y(step_3, vert, step_1);
  r_def lmin, lmaxv;
  builtins::field_min_max(lipschitz_max, lmin, lmaxv);
  log_event("Transport: max intermediate Lipschitz " + fortran_e(lmaxv, 16, 8));
  unity.initialise_unity_steps(model, reference_splitting, num_substeps, {step_1, hori, step_3});
  unity.log_courant();
}

FluxPrecomputations& FfslTransport::get_ffsl_precomputations() {
  if (!unity.is_initialised()) {
    const Field wind_flux(transporting_wind.fs_ptr(), "wind_flux");
    builtins::a_times_X(wind_flux, dt_substep, transporting_wind);
    unity.initialise_unity(model, reference_splitting, num_substeps, wind_flux);
    unity.log_courant();
  }
  return unity;
}

FluxPrecomputations& FfslTransport::get_split_ffsl_precomputations(const int splitting, const int step) {
  // wind_precomputations%get_split_ffsl_precomputations: H then V unity
  // precomputations from the wind over this fraction of the step.
  const int frac = get_splitting_fraction(splitting, step);
  if (frac < 1 || frac >= static_cast<int>(split_ffsl.size()))
    throw std::runtime_error("get_split_ffsl_precomputations: fraction out of range");
  FluxPrecomputations& fp = split_ffsl[frac];
  if (!fp.is_initialised()) {
    const r_def dt_precomp = dt_substep / static_cast<r_def>(frac);
    const Field wind_flux(transporting_wind.fs_ptr(), "wind_flux");
    builtins::a_times_X(wind_flux, dt_precomp, transporting_wind);
    fp.initialise_unity(model, splitting_hv, 1, wind_flux, true);
  }
  return fp;
}

FluxPrecomputations& FfslTransport::get_flux_precomputations() {
  if (!tracer.is_initialised() && !model.settings.transport.ffsl_unity_3d && !unity.is_initialised()) {
    // transport_controller%get_flux_precomputations without FFSL
    // precomputations: the tracer works out its own stencil extent.
    tracer.initialise_tracer(model, reference_splitting, num_substeps, ref_field, -1);
  }
  if (!tracer.is_initialised()) {
    if (!model.settings.transport.share_stencil_extent)
      throw std::runtime_error("gungho_model port: share_stencil_extent = false is not ported");
    get_ffsl_precomputations();
    const int max_courant = get_dep_stencil_extent();
    tracer.initialise_tracer(model, reference_splitting, num_substeps, ref_field, max_courant);
  }
  return tracer;
}

int FfslTransport::get_dep_stencil_extent() {
  if (model.settings.transport.share_stencil_extent && dep_extent_computed) return max_courant_num;
  if (!model.settings.transport.share_stencil_extent)
    throw std::runtime_error("gungho_model port: share_stencil_extent = false is not ported");
  FluxPrecomputations& fp = get_ffsl_precomputations();
  max_courant_num = fp.dep_stencil_extent(2, false);  // first horizontal step of V-H-V
  dep_extent_computed = true;
  return max_courant_num;
}

namespace {

// The parts of transport_counter_type and transport_metadata_type the split
// FFSL path uses, for one field.
struct FieldTransport {
  FfslTransport& tc;
  int index;          // into the transport namelist arrays
  std::string name;
  int splitting, equation_form, horizontal_monotone, vertical_monotone, ffsl_vertical_order, special_edges_monotone;
  bool log_space, reversible, enforce_min_value;
  r_def min_value;
  int horizontal_method = 2, vertical_method = 2;  // after transport_metadata%update_metadata
  int split_step = 1;        // of the substep (and of the whole step: one substep)
  Field field_n;             // the field at the start of the whole step
  std::vector<Field> fluxes; // per split step, for build_up_flux
};

// Port of ffsl_flux_z_constant_code: first-order vertical FFSL (the cheap
// update's later outer iterations).
void ffsl_flux_z_constant(const Field& flux, const Field& frac_wind, const Field& dep_dist, const Field& field,
                          const Field& detj, const r_def dt) {
  psy::invoke(ffsl_k::ffsl_flux_z_constant_kernel{}, flux, frac_wind, dep_dist, field, detj, dt);
}

// LFRIC_TRACE: a bit-exact hash of a field's owned values (debugging).
void xh_ffsl(const std::string& name, const Field& f) {
  if (!trace_enabled()) return;
  const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  std::uint64_t h = 0;
  for (int i = 0; i < f.fs().last_dof_owned(); ++i) {
    std::uint64_t bits;
    std::memcpy(&bits, &d(i), sizeof bits);
    const int r = (i + 1) % 64;
    h ^= r == 0 ? bits : (bits << r) | (bits >> (64 - r));
  }
  char buf[32];
  std::snprintf(buf, sizeof buf, "%016llX", static_cast<unsigned long long>(h));
  log_event("DBG " + name + " " + buf);
}

void ffsl_vert_transport(FieldTransport& ft, Field& mass_flux, const Field& field_np1, const Field& field_n,
                         const r_def step_dt, const int order, const bool compute_field_np1) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  const bool consistent = ft.equation_form == 3;
  const bool unity = t.ffsl_unity_3d || consistent;
  const int step = ft.split_step;
  const int m = on_shifted_mesh(model, field_n) ? 1 : 0;
  if (!unity && m != 0) throw std::runtime_error("gungho_model port: non-unity vertical FFSL on the shifted mesh is not ported");
  // Without ffsl_unity_3d the departure distances come from
  // wind_precomputations (the vertical step of its H-V precomputations for
  // this fraction) and the mass is the cell volume.
  FluxPrecomputations& fp = consistent ? ft.tc.get_flux_precomputations()
                            : t.ffsl_unity_3d ? ft.tc.get_ffsl_precomputations()
                                              : ft.tc.get_split_ffsl_precomputations(ft.splitting, step);
  const int fp_step = unity ? step : 2;
  // ffsl_1d_vert_flux_alg
  mass_flux = Field(mesh_fs(model, m, FsKind::W2V), "mass_flux");
  const Field& dep_pts_z = fp.dep_dist(fp_step, false, m);
  const Field& frac = fp.frac_flux(fp_step, false, m);
  const Field& detj = unity ? fp.ref_mass(step, m) : get_detj_at_w3(model);
  const r_def min_val = ft.enforce_min_value ? ft.min_value : 0.0;
  const Field& dz = get_dz_w3(model, m);
  xh_ffsl("vf_in", field_n);
  xh_ffsl("vf_dep", dep_pts_z);
  xh_ffsl("vf_frac", frac);
  xh_ffsl("vf_detj", detj);
  if (ft.tc.cheap_update_step) {
    // The cheap update's later outer iterations: first order.
    ffsl_flux_z_constant(mass_flux, frac, dep_pts_z, field_n, detj, step_dt);
  } else if (order == 2) {
    ffsl_flux_z_ppm(mass_flux, frac, dep_pts_z, field_n, get_fourth_dl_dz(model, m), dz, detj, step_dt,
                    ft.vertical_monotone, min_val, ft.log_space);
  } else if (order == 1 && !ft.reversible) {
    if (m != 0) throw std::runtime_error("gungho_model port: Nirvana vertical FFSL on the shifted mesh is not ported");
    // wind_mono_top: the wind's top wind_mono_top_depth layers made monotone (relaxed)
    int monotone = ft.vertical_monotone, monotone_above = 1;
    if (ft.name == "wind" && t.wind_mono_top && monotone == 1) {
      monotone = 5;  // monotone_relaxed
      const int nlayers = field_n.fs().nlayers();
      monotone_above = std::min(nlayers - 1, std::max(1, nlayers - t.wind_mono_top_depth));
    }
    ffsl_flux_z_nirvana(mass_flux, frac, dep_pts_z, field_n, get_third_dl_dz(model), dz, detj, step_dt, monotone,
                        min_val, ft.log_space, monotone_above);
  } else {
    throw std::runtime_error("gungho_model port: this vertical FFSL order is not ported");
  }
  xh_ffsl("vf_flux", mass_flux);
  if (compute_field_np1 && unity) {
    const Field increment(field_n.fs_ptr(), "increment");
    const Field& mass_n = fp.ref_mass(step, m);
    const Field& mass_np1 = fp.ref_mass(step + 1, m);
    fv_difference(increment, mass_flux, Difference::z);
    swift_inner_update(field_np1, field_n, mass_np1, mass_n, increment, step_dt);
  } else if (compute_field_np1) {
    // fv_divergence_z, then ffsl_advective_increment with the advected
    // unity of the H-V precomputations' vertical step.
    const Field increment(field_n.fs_ptr(), "increment");
    const Field& adv_one = fp.ref_field(3, m);
    psy::invoke(ffsl_k::fv_divergence_z_kernel{}, increment, mass_flux, detj);
    psy::invoke(ffsl_k::ffsl_advective_increment_kernel{}, increment, field_n, 1.0 / step_dt, adv_one);
    xh_ffsl("vf_inc", increment);
    builtins::X_minus_bY(field_np1, field_n, step_dt, increment);
  }
}

// Port of fv_divergence_3d_code.
void fv_divergence_3d_ffsl(const Field& divergence, const Field& mass_flux, const Field& detj_w3) {
  psy::invoke(ffsl_k::fv_divergence_3d_kernel{}, divergence, mass_flux, detj_w3);
}

// Port of ffsl_hori_splitting_alg with SWIFT splitting and unity 3D
// precomputations: an inner step in x and y separately (ffsl_hori_swift_inner_alg)
// and an outer step across (ffsl_hori_outer_alg).
void ffsl_hori_splitting(FieldTransport& ft, Field& mass_flux, const Field& field_np1, const Field& field_n,
                         const r_def step_dt, const bool compute_field_np1) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  if (!t.ffsl_unity_3d) throw std::runtime_error("gungho_model port: only unity 3D FFSL is ported");
  if (t.ffsl_splitting[ft.index] != 1) throw std::runtime_error("gungho_model port: only SWIFT FFSL splitting is ported");
  if (t.ffsl_outer_order != 1) throw std::runtime_error("gungho_model port: only ffsl_outer_order = 1 is ported");
  const bool consistent = ft.equation_form == 3;
  FluxPrecomputations& fp = consistent ? ft.tc.get_flux_precomputations() : ft.tc.get_ffsl_precomputations();
  const int step = ft.split_step;
  const int m = on_shifted_mesh(model, field_n) ? 1 : 0;
  const int order = t.ffsl_outer_order;
  const int halo = model.meshes.prime->halo_depth();
  const int extra_points = t.panel_edge_high_order ? 1 : 0;
  // monotone_option_special_edges
  const auto edge_monotone_of = [&](const int monotone) {
    const int sem = ft.special_edges_monotone;
    if (sem == 0) return 1;  // none
    if (sem == 2) return 6;  // positive
    return monotone;
  };
  const r_def min_val = ft.enforce_min_value ? ft.min_value : 0.0;
  const Field field_x(field_n.fs_ptr(), "field_x"), field_y(field_n.fs_ptr(), "field_y");
  const auto w2h = mesh_fs(model, m, FsKind::W2H);
  mass_flux = Field(w2h, "mass_flux");
  const Field flux(w2h, "flux"), flux_first(w2h, "flux_first");

  // --- inner step
  {
    const int dep_extent = ft.tc.get_dep_stencil_extent();
    const Field& dry_mass_n = fp.ref_mass(step, m);
    const Field& dry_mass_x = fp.ref_mass_x(step, m);
    const Field& dry_mass_y = fp.ref_mass_y(step, m);
    const Field& dep_dist = fp.dep_dist(step, false, m);
    const Field& frac = fp.frac_flux(step, false, m);
    const DepK& low = fp.dep_lowest_k(step, false, m);
    const DepK& high = fp.dep_highest_k(step, false, m);
    const int stencil_extent = std::min(dep_extent + extra_points + order, halo);
    const Field field_big_halo(field_n.fs_ptr(), "field_big_halo");
    builtins::setval_X(field_big_halo, field_n);
    ffsl_flux_xy_special_edge(model, flux_first, field_big_halo, dry_mass_n, field_big_halo, dry_mass_n, dep_dist,
                              frac, low, high, stencil_extent, dep_extent, ft.horizontal_monotone,
                              edge_monotone_of(ft.horizontal_monotone), min_val, step_dt);
    const Field increment_x(field_n.fs_ptr(), "increment_x"), increment_y(field_n.fs_ptr(), "increment_y");
    fv_difference(increment_x, flux_first, Difference::x);
    fv_difference(increment_y, flux_first, Difference::y);
    swift_inner_update(field_x, field_n, dry_mass_x, dry_mass_n, increment_x, step_dt);
    swift_inner_update(field_y, field_n, dry_mass_y, dry_mass_n, increment_y, step_dt);
    // transport_overwrite_freq 'all': the blending zone of the half-step fields is reset to the field's start values.
    if (model.settings.lam.on && model.settings.lam.onion && model.settings.lam.transport_overwrite_freq == "all") {
      overwrite_blending_zone(model, field_x, field_n, model.settings.lam.transport_boundary_depth);
      overwrite_blending_zone(model, field_y, field_n, model.settings.lam.transport_boundary_depth);
    }
  }
  // --- outer step
  {
    const int dep_extent = ft.tc.get_dep_stencil_extent();
    const Field& dry_mass_x = fp.ref_mass_x(step, m);
    const Field& dry_mass_y = fp.ref_mass_y(step, m);
    const Field& dep_dist = fp.dep_dist(step, true, m);
    const Field& frac = fp.frac_flux(step, true, m);
    const DepK& low = fp.dep_lowest_k(step, true, m);
    const DepK& high = fp.dep_highest_k(step, true, m);
    const int stencil_extent = std::min(dep_extent + extra_points + order, halo);
    const Field fx_big(field_n.fs_ptr(), "field_x_big_halo"), fy_big(field_n.fs_ptr(), "field_y_big_halo");
    builtins::setval_X(fx_big, field_x);
    builtins::setval_X(fy_big, field_y);
    ffsl_flux_xy_special_edge(model, flux, fy_big, dry_mass_y, fx_big, dry_mass_x, dep_dist, frac, low, high,
                              stencil_extent, dep_extent, ft.horizontal_monotone,
                              edge_monotone_of(ft.horizontal_monotone), min_val, step_dt);
    if (compute_field_np1) {
      const Field& dry_mass_np1 = fp.ref_mass(step + 1, m);
      const Field increment_x(field_n.fs_ptr(), "increment_x"), increment_y(field_n.fs_ptr(), "increment_y");
      fv_difference(increment_x, flux, Difference::x);
      fv_difference(increment_y, flux, Difference::y);
      swift_outer_update(field_np1, field_x, field_y, dry_mass_np1, dry_mass_x, dry_mass_y, increment_x,
                         increment_y, step_dt);
    }
  }
  if (ft.equation_form == 1 || ft.equation_form == 3) builtins::aX_plus_bY(mass_flux, 0.5, flux_first, 0.5, flux);
}

// Port of combine_w2_field_kernel with face selectors.
void combine_w2_field_ffsl(Model& model, const Field& uvw, const Field& uv, const Field& w) {
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  psy::invoke(sci_k::combine_w2_field_kernel<>{}, uvw, uv, w, psy::read_only(c.face_selector_ew, *c.w3_2d),
              psy::read_only(c.face_selector_ns, *c.w3_2d));
}

// Port of end_of_conservative_step_alg (no minimum value, no limited area).
void end_of_conservative_step(FieldTransport& ft, const Field& field_np1, const Field& field_in, const Field& flux) {
  Model& model = ft.tc.model;
  const bool final_split_step = ft.split_step == get_num_split_steps(ft.splitting);
  if (!final_split_step) {
    const Field copy(flux.fs_ptr(), "flux_copy");
    builtins::setval_X(copy, flux);
    ft.fluxes[ft.split_step - 1] = copy;
  }
  Field sum_flux;
  if (final_split_step) {
    const Field increment(field_np1.fs_ptr(), "increment");
    sum_flux = Field(model.fs(FsKind::W2), "sum_flux");
    // build_up_flux for V-H-V
    const Field sum_vert_flux(model.fs(FsKind::W2V), "sum_vert_flux");
    builtins::X_plus_Y(sum_vert_flux, ft.fluxes[0], flux);
    combine_w2_field_ffsl(model, sum_flux, ft.fluxes[1], sum_vert_flux);
    fv_divergence_3d_ffsl(increment, sum_flux, get_detj_at_w3(model));
    builtins::X_minus_Y(field_np1, ft.field_n, increment);
    if (ft.enforce_min_value) throw std::runtime_error("gungho_model port: FFSL minimum values are not ported");
  }
  end_of_transport_step_overwrite(model, field_np1, ft.field_n, field_in, final_split_step);
  if (ft.name == "density") {
    ft.tc.get_flux_precomputations().initialise_step(ft.split_step, flux);
    if (final_split_step) ft.tc.get_flux_precomputations().set_total_ref_flux(sum_flux);
  }
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_conservative_step", field_np1);
}

// Ports of inject_wt_to_sh_w3_kernel and inject_sh_w3_to_wt_kernel: theta
// points are the shifted mesh's cell centres, except at the bottom and top.
void inject_wt_to_sh_w3(const Field& sh, const Field& wt) {
  psy::invoke(ffsl_k::inject_wt_to_sh_w3_kernel{}, sh, wt);
}

void inject_sh_w3_to_wt(const Field& wt, const Field& sh) {
  psy::invoke(ffsl_k::inject_sh_w3_to_wt_kernel{}, wt, sh);
}

// Port of get_rmultiplicity_fv for W2H on the shifted mesh: one over the
// number of cells sharing each face.
const Field& rmultiplicity_impl(Model& model, const int m, const FsKind kind) {
  const auto fs = mesh_fs(model, m, kind);
  Field& r = state(model).rmultiplicity[fs.get()];
  if (!r.is_initialised()) {
    const Field mult(fs, "multiplicity"), ones(fs, "ones");
    builtins::setval_c(mult, 0.0);
    builtins::setval_c(ones, 1.0);
    psy::invoke(kernels::multiplicity_kernel{}, mult);
    r = Field(fs, "rmultiplicity");
    builtins::X_divideby_Y(r, ones, mult);
  }
  return r;
}

const Field& rmultiplicity_w2h_impl(Model& model, const int m) { return rmultiplicity_impl(model, m, FsKind::W2H); }

// Port of w3_to_w2_average_kernel for a W2H field: each face the
// multiplicity-weighted sum of its cells' values. The loop includes the first
// halo cells; invoke exchanges w3 and rmult to depth 1 where they are dirty.
void w3_to_w2_average_impl(const Field& w2, const Field& w3, const Field& rmult) {
  if (w2.fs().ndf() != 4 && w2.fs().ndf() != 6) throw std::runtime_error("w3_to_w2_average: lowest order only");
  psy::invoke(ffsl_k::w3_to_w2_average_kernel{}, w2, w3, rmult);
}

// Port of theta_dispersion_factor_code.
void theta_dispersion_factor(const Field& dtheta, const Field& theta, const Field& height_wt, const bool logspace) {
  psy::invoke(ffsl_k::theta_dispersion_factor_kernel{}, dtheta, theta, height_wt, logspace);
}

// Port of consistent_dispersion_code: the dispersion correction to a
// shifted-mesh horizontal flux, from the prime mesh's dry flux.
void consistent_dispersion(Model& model, const Field& correction, const Field& dry_flux_prime,
                           const Field& theta_factor) {
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  psy::invoke(ffsl_k::consistent_dispersion_kernel{}, correction, dry_flux_prime, theta_factor,
              psy::read_only(c.face_selector_ew, *c.w3_2d), psy::read_only(c.face_selector_ns, *c.w3_2d));
}

// Port of end_of_consistent_step_alg for a Wtheta field transported on the
// shifted mesh (no minimum value, no limited area), with the theta
// dispersion correction.
void end_of_consistent_step(FieldTransport& ft, const Field& field_np1, const Field& field_in, const Field& flux) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  FluxPrecomputations& fp = ft.tc.get_flux_precomputations();
  // (FFSL passes compute_field_np1=.false.: only the theta dispersion correction rebuilds field_np1 from the fluxes,
  // so a W3 tracer needs just the flux bookkeeping and the minimum value)
  if (field_np1.fs().kind() != FsKind::Wtheta && field_np1.fs().kind() != FsKind::W3)
    throw std::runtime_error("gungho_model port: consistent FFSL is ported for Wtheta and W3 fields only");
  if (ft.enforce_min_value && t.min_val_method != "clipping")
    throw std::runtime_error("gungho_model port: only min_val_method = 'clipping' is ported");
  const Field& mr_start = ft.field_n;
  const bool final_split_step = ft.split_step == get_num_split_steps(ft.splitting);
  const bool is_theta = ft.name == "potential_temperature" || ft.name == "theta";
  const bool to_compute_field_np1 = t.theta_dispersion_correction && is_theta && final_split_step;
  if (t.theta_dispersion_correction && is_theta && flux.fs().kind() == FsKind::W2H) {
    const auto sh_w3 = mesh_fs(model, 1, FsKind::W3);
    const Field& rmult = rmultiplicity_w2h_impl(model, 1);
    const Field& dry_flux = fp.ref_flux(ft.split_step, 0);
    const Field theta_factor_wt(mr_start.fs_ptr(), "theta_factor_wt");
    const Field theta_factor_w2(flux.fs_ptr(), "theta_factor_w2_shifted");
    const Field theta_factor_w3(sh_w3, "theta_factor_w3_shifted");
    const Field correction(flux.fs_ptr(), "flux_correction");
    theta_dispersion_factor(theta_factor_wt, mr_start, model.height_wth, ft.log_space);
    inject_wt_to_sh_w3(theta_factor_w3, theta_factor_wt);
    builtins::setval_c(theta_factor_w2, 0.0);
    w3_to_w2_average_impl(theta_factor_w2, theta_factor_w3, rmult);
    builtins::setval_c(correction, 0.0);
    consistent_dispersion(model, correction, dry_flux, theta_factor_w2);
    builtins::inc_X_plus_Y(flux, correction);
    if (std::getenv("LFRIC_DUMP_NP1")) {
      static int ncall = 0;
      const auto dump = [&](const char* tag, const Field& f) {
        ++ncall;
        const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
        char fname[64];
        std::snprintf(fname, sizeof fname, "port_%s_%03d.bin", tag, ncall);
        std::FILE* out = std::fopen(fname, "wb");
        std::fwrite(d.data(), sizeof(r_def), f.fs().last_dof_owned(), out);
        std::fclose(out);
      };
      dump("tfwt", theta_factor_wt);
      dump("tfw2", theta_factor_w2);
      dump("tfw3", theta_factor_w3);
      dump("corr", correction);
    }
  }
  if (!final_split_step && std::getenv("LFRIC_DUMP_NP1")) {
    static int ncall = 0;
    ++ncall;
    const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), flux.data());
    char fname[64];
    std::snprintf(fname, sizeof fname, "port_stepflux_%03d.bin", ncall);
    std::FILE* out = std::fopen(fname, "wb");
    std::fwrite(d.data(), sizeof(r_def), flux.fs().last_dof_owned(), out);
    std::fclose(out);
  }
  if (!final_split_step) {
    const Field copy(flux.fs_ptr(), "flux_copy");
    builtins::setval_X(copy, flux);
    ft.fluxes[ft.split_step - 1] = copy;
  }
  if (final_split_step && to_compute_field_np1) {
    if (ft.enforce_min_value)
      throw std::runtime_error("gungho_model port: consistent transport rebuilt from fluxes with a minimum value is not ported");
    const int start_index = 1, np1_index = ft.split_step + 1;
    const auto sh_w3 = mesh_fs(model, 1, FsKind::W3);
    const Field& rho_d_start = fp.ref_field(start_index, 1);
    const Field& rho_d_np1 = fp.ref_field(np1_index, 1);
    const Field& detj = mesh_detj(model, 1);
    const Field mr_sh_start(sh_w3, "mr_sh_w3_start"), mr_sh_np1(sh_w3, "mr_sh_w3_np1"), rho_X_start(sh_w3),
        rho_X_np1(sh_w3), increment(sh_w3);
    const Field sum_flux(mesh_fs(model, 1, FsKind::W2), "sum_flux");
    inject_wt_to_sh_w3(mr_sh_start, mr_start);
    builtins::X_times_Y(rho_X_start, mr_sh_start, rho_d_start);
    // build_up_flux for V-H-V
    const Field sum_vert_flux(mesh_fs(model, 1, FsKind::W2V), "sum_vert_flux");
    builtins::X_plus_Y(sum_vert_flux, ft.fluxes[0], flux);
    combine_w2_field_ffsl(model, sum_flux, ft.fluxes[1], sum_vert_flux);
    if (std::getenv("LFRIC_DUMP_NP1")) {
      static int ncall = 0;
      ++ncall;
      const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), sum_flux.data());
      char fname[64];
      std::snprintf(fname, sizeof fname, "port_sumflux_%03d.bin", ncall);
      std::FILE* out = std::fopen(fname, "wb");
      std::fwrite(d.data(), sizeof(r_def), sum_flux.fs().last_dof_owned(), out);
      std::fclose(out);
    }
    fv_divergence_3d_ffsl(increment, sum_flux, detj);
    builtins::X_minus_Y(rho_X_np1, rho_X_start, increment);
    builtins::X_divideby_Y(mr_sh_np1, rho_X_np1, rho_d_np1);
    inject_sh_w3_to_wt(field_np1, mr_sh_np1);
  }
  if (ft.enforce_min_value && final_split_step) builtins::inc_max_aX(ft.min_value, field_np1);
  end_of_transport_step_overwrite(model, field_np1, mr_start, field_in, final_split_step);
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_consistent_step", field_np1);
  if (final_split_step && std::getenv("LFRIC_DUMP_NP1")) {
    static int ncall = 0;
    ++ncall;
    const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), field_np1.data());
    char fname[64];
    std::snprintf(fname, sizeof fname, "port_eocs_%03d.bin", ncall);
    std::FILE* out = std::fopen(fname, "wb");
    std::fwrite(d.data(), sizeof(r_def), field_np1.fs().last_dof_owned(), out);
    std::fclose(out);
  }
}

}  // namespace

// Port of end_of_consistent_step_alg for a Wtheta field transported by the
// unsplit (3D) method of lines: the field rebuilt from the dry density and
// the flux on the shifted mesh, with the theta dispersion correction and
// min_val_method 'clipping'.
void mol_end_of_consistent_step(FfslTransport& tc, const std::string& name, const bool log_space, const bool enforce_min,
                                const r_def min_value, const Field& field_np1, const Field& mr_start, const Field& flux) {
  Model& model = tc.model;
  const NamelistTransport& t = model.settings.transport;
  FluxPrecomputations& fp = tc.get_flux_precomputations();
  if (field_np1.fs().kind() != FsKind::Wtheta)
    throw std::runtime_error("gungho_model port: consistent method-of-lines transport is ported for Wtheta fields only");
  if (enforce_min && t.min_val_method != "clipping")
    throw std::runtime_error("gungho_model port: only min_val_method = 'clipping' is ported");
  const auto sh_w3 = mesh_fs(model, 1, FsKind::W3);
  const bool is_theta = name == "potential_temperature" || name == "theta";
  if (t.theta_dispersion_correction && is_theta) {
    const Field& rmult = rmultiplicity_impl(model, 1, flux.fs().kind());
    const Field& dry_flux = fp.ref_flux(1, 0);
    const Field theta_factor_wt(mr_start.fs_ptr(), "theta_factor_wt");
    const Field theta_factor_w2(flux.fs_ptr(), "theta_factor_w2_shifted");
    const Field theta_factor_w3(sh_w3, "theta_factor_w3_shifted");
    const Field correction(flux.fs_ptr(), "flux_correction");
    theta_dispersion_factor(theta_factor_wt, mr_start, model.height_wth, log_space);
    int c = trdump_call("theta_dispersion_factor");
    trdump("theta_dispersion_factor", c, "in", "mr_start_data", mr_start);
    trdump("theta_dispersion_factor", c, "out", "theta_factor_wt_data", theta_factor_wt);
    inject_wt_to_sh_w3(theta_factor_w3, theta_factor_wt);
    builtins::setval_c(theta_factor_w2, 0.0);
    w3_to_w2_average_impl(theta_factor_w2, theta_factor_w3, rmult);
    c = trdump_call("w3_to_w2_average.7");
    trdump("w3_to_w2_average.7", c, "in", "theta_factor_w3_shifted_data", theta_factor_w3);
    trdump("w3_to_w2_average.7", c, "out", "theta_factor_w2_shifted_data", theta_factor_w2);
    builtins::setval_c(correction, 0.0);
    consistent_dispersion(model, correction, dry_flux, theta_factor_w2);
    c = trdump_call("consistent_dispersion");
    trdump("consistent_dispersion", c, "in", "dry_flux_data", dry_flux);
    trdump("consistent_dispersion", c, "out", "flux_correction_data", correction);
    builtins::inc_X_plus_Y(flux, correction);
  }
  const Field& rho_d_start = fp.ref_field(1, 1);
  const Field& rho_d_np1 = fp.ref_field(2, 1);
  const Field& detj = mesh_detj(model, 1);
  const Field rho_X_start(sh_w3, "rho_X_start"), rho_X_np1(sh_w3, "rho_X_np1"), increment(sh_w3, "increment");
  // With a minimum value the field's Wtheta dofs are used as the shifted W3 ones directly.
  if (enforce_min) {
    builtins::X_times_Y(rho_X_start, mr_start.viewed_on(sh_w3), rho_d_start);
  } else {
    const Field mr_sh_start(sh_w3, "mr_sh_w3_start");
    inject_wt_to_sh_w3(mr_sh_start, mr_start);
    builtins::X_times_Y(rho_X_start, mr_sh_start, rho_d_start);
  }
  // build_up_flux: one 3D step, the flux itself.
  const Field sum_flux(flux.fs_ptr(), "sum_flux");
  builtins::setval_c(sum_flux, 0.0);
  builtins::inc_X_plus_Y(sum_flux, flux);
  fv_divergence_3d_ffsl(increment, sum_flux, detj);
  {
    const int c = trdump_call("fv_divergence_3d.3");
    trdump("fv_divergence_3d.3", c, "in", "sum_flux_data", sum_flux);
    trdump("fv_divergence_3d.3", c, "in", "detj_at_w3_data", detj);
    trdump("fv_divergence_3d.3", c, "out", "increment_data", increment);
    trdump("fv_divergence_3d.3", c, "in", "rho_d_start", rho_d_start);
    trdump("fv_divergence_3d.3", c, "in", "rho_d_np1", rho_d_np1);
  }
  builtins::X_minus_Y(rho_X_np1, rho_X_start, increment);
  if (enforce_min) {
    builtins::X_divideby_Y(field_np1, rho_X_np1.viewed_on(field_np1.fs_ptr()), rho_d_np1.viewed_on(field_np1.fs_ptr()));
  } else {
    const Field mr_sh_np1(sh_w3, "mr_sh_w3_np1");
    builtins::X_divideby_Y(mr_sh_np1, rho_X_np1, rho_d_np1);
    inject_sh_w3_to_wt(field_np1, mr_sh_np1);
  }
  if (enforce_min) builtins::inc_max_aX(min_value, field_np1);
  end_of_transport_step_overwrite(model, field_np1, mr_start, mr_start, true);
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_consistent_step", field_np1);
}

void wt_to_sh_w3(const Field& sh, const Field& wt) { inject_wt_to_sh_w3(sh, wt); }

// Debugging aid: with LFRIC_TRDUMP=<dir>, the owned values of a kernel call's fields, as
// <dir>/<key>_<call>_r<rank>_<in|out>_<name>.bin (doubles), to compare with Fortran kernel captures.
int trdump_call(const std::string& key) {
  static const bool on = std::getenv("LFRIC_TRDUMP") != nullptr;
  if (!on) return 0;
  static std::map<std::string, int> calls;
  return ++calls[key];
}
void trdump(const std::string& key, const int call, const char* tag, const char* name, const Field& f) {
  const char* dir = std::getenv("LFRIC_TRDUMP");
  if (!dir) return;
  const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  char fname[512];
  std::snprintf(fname, sizeof fname, "%s/%s_%d_r%d_%s_%s.bin", dir, key.c_str(), call, lfric::parallel::rank(), tag,
                name);
  std::FILE* out = std::fopen(fname, "wb");
  std::fwrite(d.data(), sizeof(r_def), (std::getenv("LFRIC_TRDUMP_FULL") ? static_cast<int>(d.extent(0)) : f.fs().last_dof_owned()), out);
  std::fclose(out);
}


namespace {

// Port of ffsl_control for one split step.

// ---------------------------------------------------------------------------
// Vertical semi-Lagrangian transport in advective form
// (vertical_sl_advective_alg: compute_vertical_{linear,cubic}_coef and
// vertical_cubic_sl kernels, sl_support_mod), on W3 and Wtheta columns.
// ---------------------------------------------------------------------------


// gfortran's SIGN(a, b): |a| with the sign bit of b.

// The departure level of every Wtheta level of a column, and the W3 version,
// as compute_vertical_*_coef_code (1-based arrays; index 0 unused).
// (order: 0 linear, 1 cubic Hermite, 2 cubic)
const FfslTransport::SlWeights& sl_weights(FfslTransport& tc, const Field& field, const int order, const int splitting,
                                           const int step) {
  Model& model = tc.model;
  const FunctionSpace& fs = field.fs();
  const bool wtheta = fs.kind() == FsKind::Wtheta;
  const int frac = get_splitting_fraction(splitting, step);
  const int s = wtheta ? 1 : fs.kind() == FsKind::W2H ? 2 : 0, o = order;
  const bool cubic = order > 0, hermite = order == 1;
  FfslTransport::SlWeights& w = tc.sl_weights[s][o][frac];
  if (tc.sl_weights_built[s][o][frac]) return w;
  if (!model.settings.departure_vertical_method.empty() && model.settings.departure_vertical_method != "timeaverage")
    throw std::runtime_error("gungho_model port: only the 'timeaverage' vertical departure method is ported");
  // get_dep_dist_z: the vertical step of the split FFSL precomputations.
  FluxPrecomputations& fp = tc.get_split_ffsl_precomputations(splitting, step);
  const Field& dep = fp.dep_dist(2, false, 0);
  const Field& height = model.height_wth;
  if (fs.nlayers() + 2 > ffsl_k::vsl_max_levels)
    throw std::runtime_error("gungho_model port: too many levels for vertical semi-Lagrangian transport");
  // compute_sl_coefficients_alg: the coefficients and levels as fields on the transported field's space.
  for (int i = 0; i < 4; ++i) {
    w.coef[i] = Field(field.fs_ptr(), "sl_coeffs");
    w.index[i] = FieldT<int>(field.fs_ptr(), "sl_indices");
  }
  constexpr int dep_depth = 1;
  if (cubic)
    psy::invoke(ffsl_k::compute_vertical_cubic_coef_kernel{}, psy::stencil(dep, dep_depth),
                psy::stencil(height, dep_depth), w.coef[0], w.coef[1], w.coef[2], w.coef[3], w.index[0], w.index[1],
                w.index[2], w.index[3], hermite);
  else
    psy::invoke(ffsl_k::compute_vertical_linear_coef_kernel{}, psy::stencil(dep, dep_depth),
                psy::stencil(height, dep_depth), w.coef[0], w.coef[1]);
  tc.sl_weights_built[s][o][frac] = true;
  return w;
}

// vertical_sl_advective_alg with cubic Hermite interpolation (reversible).
void vertical_sl_advective(FieldTransport& ft, const Field& field_np1, const Field& field_n) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  if (t.vertical_sl_order != "cubic")
    throw std::runtime_error("gungho_model port: only cubic vertical semi-Lagrangian transport is ported");
  const int monotone = ft.vertical_monotone, monotone_order = t.vertical_monotone_order[ft.index];
  if (monotone != 1 && monotone != 4 && monotone != 5) throw std::runtime_error("vertical_sl_advective: Invalid monotone");
  const FunctionSpace& fs = field_n.fs();
  if (fs.kind() != FsKind::W3 && fs.kind() != FsKind::Wtheta && fs.kind() != FsKind::W2H)
    throw std::runtime_error("gungho_model port: vertical semi-Lagrangian transport of this space is not ported");
  builtins::setval_X(field_np1, field_n);
  // (a reversible field: cubic Hermite, else the cubic of vertical_sl_order)
  const FfslTransport::SlWeights& lin = sl_weights(ft.tc, field_n, 0, ft.splitting, ft.split_step);
  const FfslTransport::SlWeights& cub = sl_weights(ft.tc, field_n, ft.reversible ? 1 : 2, ft.splitting, ft.split_step);
  psy::invoke(ffsl_k::vertical_cubic_sl_kernel{}, field_np1, cub.coef[0], cub.coef[1], cub.coef[2], cub.coef[3],
              cub.index[0], cub.index[1], cub.index[2], cub.index[3], lin.coef[0], lin.coef[1], monotone,
              monotone_order, ft.log_space);
  // end_of_advective_step_alg
  if (ft.split_step == get_num_split_steps(ft.splitting) && ft.enforce_min_value)
    builtins::inc_max_aX(ft.min_value, field_np1);
  end_of_transport_step_overwrite(ft.tc.model, field_np1, ft.field_n, field_n,
                                  ft.split_step == get_num_split_steps(ft.splitting));
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_advective_step", field_np1);
}


// ---------------------------------------------------------------------------
// Horizontal semi-Lagrangian transport in advective form
// (horizontal_sl_advective_alg; horizontal_linear_sl, horizontal_cubic_sl and
// horizontal_cubic_sl_sphere kernels), on W3 and Wtheta columns.
// ---------------------------------------------------------------------------

// Port of horizontal_linear_sl_kernel: both directions' interpolations of one
// field (ffsl_k::horizontal_linear_sl_kernel).
void horizontal_linear_sl(const Field& field_x, const Field& field_y, const Field& field,
                          const int stencil_extent, const Field& dep_dist) {
  const FunctionSpace& fs = field.fs();
  const bool wtheta = fs.kind() == FsKind::Wtheta;
  const int nlayers = fs.nlayers(), nl = wtheta ? nlayers + 1 : nlayers;
  if (nl > ffsl_k::hsl_maxl || stencil_extent > (ffsl_k::hsl_maxs - 1) / 2)
    throw std::runtime_error("horizontal_linear_sl: column or stencil too large");
  psy::invoke(ffsl_k::horizontal_linear_sl_kernel{stencil_extent}, field_x, field_y, psy::stencil(field, stencil_extent),
              dep_dist);
}

// Port of horizontal_cubic_sl_sphere_kernel (ffsl_k::horizontal_cubic_sl_sphere_kernel).
void horizontal_cubic_sl_sphere(Model& model, const Field& increment_x, const Field& increment_y,
                                const Field& field_x, const Field& field_y, const int stencil_extent,
                                const Field& dep_dist, const int monotone) {
  const FunctionSpace& fs = field_x.fs();
  const bool wtheta = fs.kind() == FsKind::Wtheta;
  const int nlayers = fs.nlayers(), nl = wtheta ? nlayers + 1 : nlayers;
  if (nl > ffsl_k::hsl_maxl || stencil_extent > (ffsl_k::hsl_maxs - 1) / 2)
    throw std::runtime_error("horizontal_cubic_sl_sphere: column or stencil too large");
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  (void)c;
  const auto& ped = state(model).panel_edge_fields;
  psy::invoke(ffsl_k::horizontal_cubic_sl_sphere_kernel{stencil_extent}, increment_x, increment_y,
              psy::stencil(field_x, stencil_extent), psy::stencil(field_y, stencil_extent), dep_dist,
              model.coordinates.panel_id, ped, monotone);
}

// horizontal_sl_advective_alg: a horizontal split step of advective semi-Lagrangian
// transport by COSMIC splitting: linear half steps, then cubic interpolation.
// Debugging aid (LFRIC_DUMP_XH): the stages of each call as raw binary files phs<call>_<stage>.bin
static void hsl_dump(int call, const char* stage, const Field& f) {
  const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  std::FILE* o = std::fopen(("phs" + std::to_string(call) + "_" + stage + ".bin").c_str(), "wb");
  std::fwrite(d.data(), sizeof(r_def), f.fs().last_dof_owned(), o);
  std::fclose(o);
}

void horizontal_sl_advective(FieldTransport& ft, const Field& field_np1, const Field& field_n) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  const FunctionSpace& fs = field_n.fs();
  const bool w2h = fs.kind() == FsKind::W2H;
  if (fs.kind() != FsKind::W3 && fs.kind() != FsKind::Wtheta && !w2h)
    throw std::runtime_error("gungho_model port: horizontal semi-Lagrangian transport of this space is not ported");
  // (a limited area on the sphere takes the planar kernels)
  const bool cubed_sphere = model.u.fs().mesh().is_spherical() && model.u.fs().mesh().is_topology_periodic();
  if (cubed_sphere && w2h)
    throw std::runtime_error("gungho_model port: horizontal semi-Lagrangian transport of W2H on the sphere is not ported");
  constexpr int dep_pt_depth = 1;  // (the dep_pts stencil of the W2H kernels)
  if (t.panel_edge_treatment == "extended_mesh")
    throw std::runtime_error("gungho_model port: extended-mesh semi-Lagrangian transport is not ported");
  const int step = ft.split_step;
  const r_def dt = get_splitting_factor(ft.splitting, step) * ft.tc.dt_substep;
  const Field* dep_dist;
  int dep_extent;
  if (ft.splitting == ft.tc.reference_splitting && t.share_stencil_extent && t.ffsl_unity_3d) {
    dep_dist = &ft.tc.get_ffsl_precomputations().dep_dist(step, false, 0);
    dep_extent = ft.tc.get_dep_stencil_extent();
  } else {
    FluxPrecomputations& fp = ft.tc.get_split_ffsl_precomputations(ft.splitting, step);
    dep_dist = &fp.dep_dist(1, false, 0);
    dep_extent = fp.dep_stencil_extent(1, false, 0);
  }
  const int halo = model.meshes.prime->halo_depth();
  const std::shared_ptr<const FunctionSpace>& sp = field_n.fs_ptr();
  const Field field_x(sp, "field_x"), field_y(sp, "field_y"), field_xp(sp, "field_xp"), field_yp(sp, "field_yp");
  const Field half_increment_x(sp, "half_increment_x"), half_increment_y(sp, "half_increment_y");
  const Field increment_x(sp, "increment_x"), increment_y(sp, "increment_y"), increment(sp, "increment");
  // First advective step with linear interpolation
  const Field field_big_halo(sp, "field_big_halo");
  builtins::setval_X(field_big_halo, field_n);
  if (w2h)
    psy::invoke(ffsl_k::horizontal_linear_sl_w2h_kernel{dep_extent}, field_xp, field_yp,
                psy::stencil(field_big_halo, dep_extent), psy::stencil(*dep_dist, dep_pt_depth));
  else
    horizontal_linear_sl(field_xp, field_yp, field_big_halo, dep_extent, *dep_dist);
  const r_def one_over_dt = 1.0 / dt, half_dt = 0.5 * dt;
  builtins::X_minus_Y(half_increment_x, field_n, field_xp);
  builtins::inc_a_times_X(one_over_dt, half_increment_x);
  builtins::X_minus_bY(field_x, field_n, half_dt, half_increment_x);
  builtins::X_minus_Y(half_increment_y, field_n, field_yp);
  builtins::inc_a_times_X(one_over_dt, half_increment_y);
  builtins::X_minus_bY(field_y, field_n, half_dt, half_increment_y);
  // transport_overwrite_freq 'all': the blending zone of the half-step fields is reset to the field's start values.
  if (model.settings.lam.on && model.settings.lam.onion && model.settings.lam.transport_overwrite_freq == "all") {
    overwrite_blending_zone(model, field_x, field_n, model.settings.lam.transport_boundary_depth);
    overwrite_blending_zone(model, field_y, field_n, model.settings.lam.transport_boundary_depth);
  }
  static int dump_call = 0;
  const bool dump = std::getenv("LFRIC_DUMP_XH") != nullptr;
  if (dump) {
    ++dump_call;
    hsl_dump(dump_call, "n", field_n);
    hsl_dump(dump_call, "dep", *dep_dist);
    hsl_dump(dump_call, "xp", field_xp);
    hsl_dump(dump_call, "yp", field_yp);
    hsl_dump(dump_call, "x", field_x);
    hsl_dump(dump_call, "y", field_y);
  }
  // Final advective step with cubic interpolation
  const int stencil_extent = std::min(dep_extent + 1, halo);
  const Field field_x_big_halo(sp, "field_x_big_halo"), field_y_big_halo(sp, "field_y_big_halo");
  builtins::setval_X(field_x_big_halo, field_x);
  builtins::setval_X(field_y_big_halo, field_y);
  if (cubed_sphere)
    horizontal_cubic_sl_sphere(model, increment_x, increment_y, field_x_big_halo, field_y_big_halo, stencil_extent,
                               *dep_dist, ft.horizontal_monotone);
  else if (w2h)
    psy::invoke(ffsl_k::horizontal_cubic_sl_w2h_kernel{stencil_extent}, increment_x, increment_y,
                psy::stencil(field_x_big_halo, stencil_extent), psy::stencil(field_y_big_halo, stencil_extent),
                psy::stencil(*dep_dist, dep_pt_depth), ft.horizontal_monotone);
  else
    psy::invoke(ffsl_k::horizontal_cubic_sl_kernel{stencil_extent}, increment_x, increment_y,
                psy::stencil(field_x_big_halo, stencil_extent), psy::stencil(field_y_big_halo, stencil_extent),
                *dep_dist, ft.horizontal_monotone);
  builtins::X_plus_Y(increment, increment_x, increment_y);
  builtins::X_plus_Y(field_np1, field_n, increment);
  // end_of_advective_step_alg
  if (ft.split_step == get_num_split_steps(ft.splitting) && ft.enforce_min_value)
    builtins::inc_max_aX(ft.min_value, field_np1);
  end_of_transport_step_overwrite(ft.tc.model, field_np1, ft.field_n, field_n,
                                  ft.split_step == get_num_split_steps(ft.splitting));
  if (dump) {
    hsl_dump(dump_call, "ix", increment_x);
    hsl_dump(dump_call, "iy", increment_y);
    hsl_dump(dump_call, "np1", field_np1);
  }
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_advective_step", field_np1);
}


void ffsl_control(FieldTransport& ft, const Field& field_np1, const Field& field_n) {
  const Direction direction = get_splitting_direction(ft.splitting, ft.split_step);
  {
    // split_transport_field: the method for this direction.
    const int method = direction == Direction::v ? ft.vertical_method : ft.horizontal_method;
    if (method == 1) {
      Field flux;
      mol_split_step(ft.tc, ft.index, ft.splitting, ft.split_step, field_np1, field_n,
                     ft.equation_form == 1 ? &flux : nullptr);
      if (ft.equation_form == 1) {
        // The step's flux on W2H or W2V, as the Fortran's directional wind gives it.
        Model& model = ft.tc.model;
        const Field flux_h(model.fs(FsKind::W2H), "flux_h"), flux_v(model.fs(FsKind::W2V), "flux_v");
        split_w2_field_ffsl(model, flux_h, flux_v, flux);
        end_of_conservative_step(ft, field_np1, field_n, direction == Direction::h ? flux_h : flux_v);
      }
      return;
    }
    if (method == 3) {
      if (ft.equation_form != 2)
        throw std::runtime_error("gungho_model port: only advective semi-Lagrangian transport is ported");
      if (direction == Direction::v)
        vertical_sl_advective(ft, field_np1, field_n);
      else if (direction == Direction::h)
        horizontal_sl_advective(ft, field_np1, field_n);
      else
        throw std::runtime_error("gungho_model port: 3D semi-Lagrangian transport is not ported");
      return;
    }
    if (method != 2) throw std::runtime_error("gungho_model port: this split transport method is not ported");
  }
  ft.tc.get_flux_precomputations();
  const r_def step_dt = get_splitting_factor(ft.splitting, ft.split_step) * ft.tc.dt_substep;
  const bool compute_adv_field =
      ft.equation_form == 2 || ft.equation_form == 3 || ft.split_step != get_num_split_steps(ft.splitting);
  Model& model = ft.tc.model;
  const bool wtheta = field_n.fs().kind() == FsKind::Wtheta;
  Field fn = field_n, fnp1 = field_np1;
  if (wtheta) {
    // Transport on the shifted mesh, where theta points are cell centres.
    const auto sh_w3 = mesh_fs(model, 1, FsKind::W3);
    fn = Field(sh_w3, "field_n_w3_shifted");
    fnp1 = Field(sh_w3, "field_np1_w3_shifted");
    // With a minimum value (moisture) the Fortran copies dof for dof rather
    // than injecting; the two spaces number their dofs alike.
    if (ft.enforce_min_value)
      builtins::setval_X(fn, field_n.viewed_on(sh_w3));
    else
      inject_wt_to_sh_w3(fn, field_n);
  }
  Field mass_flux;
  switch (direction) {
    case Direction::v:
      ffsl_vert_transport(ft, mass_flux, fnp1, fn, step_dt, ft.ffsl_vertical_order, compute_adv_field);
      break;
    case Direction::h:
      ffsl_hori_splitting(ft, mass_flux, fnp1, fn, step_dt, compute_adv_field);
      break;
    case Direction::d3: throw std::runtime_error("gungho_model port: 3D FFSL is not ported");
  }

  if (wtheta && compute_adv_field) {
    if (ft.enforce_min_value)
      builtins::setval_X(field_np1.viewed_on(fnp1.fs_ptr()), fnp1);
    else
      inject_sh_w3_to_wt(field_np1, fnp1);
  }
  if (compute_adv_field) trace_bits("ffsl_np1", wtheta ? field_np1 : fnp1);
  if (compute_adv_field && std::getenv("LFRIC_DUMP_NP1")) {
    static int ncall = 0;
    ++ncall;
    const Field& f = wtheta ? field_np1 : fnp1;
    const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
    char fname[64];
    std::snprintf(fname, sizeof fname, "port_np1_%03d.bin", ncall);
    std::FILE* out = std::fopen(fname, "wb");
    std::fwrite(d.data(), sizeof(r_def), f.fs().last_dof_owned(), out);
    std::fclose(out);
  }
  trace_bits("ffsl_flux", mass_flux);
  switch (ft.equation_form) {
    case 1:
      builtins::inc_a_times_X(step_dt, mass_flux);
      end_of_conservative_step(ft, field_np1, field_n, mass_flux);
      break;
    case 3:
      builtins::inc_a_times_X(step_dt, mass_flux);
      end_of_consistent_step(ft, field_np1, field_n, mass_flux);
      break;
    case 2:
      // end_of_advective_step_alg
      if (ft.split_step == get_num_split_steps(ft.splitting) && ft.enforce_min_value)
        builtins::inc_max_aX(ft.min_value, field_np1);
      end_of_transport_step_overwrite(ft.tc.model, field_np1, ft.field_n, field_n,
                                      ft.split_step == get_num_split_steps(ft.splitting));
      log_field_minmax(LogLevel::Debug, "field_np1: end_of_advective_step", field_np1);
      break;
    default: throw std::runtime_error("gungho_model port: this FFSL equation form is not ported yet");
  }
}

}  // namespace

void ffsl_split_transport_field(FfslTransport& tc, const Field& field_np1, const Field& field_n,
                                const int field_index) {
  const NamelistTransport& t = tc.model.settings.transport;
  const int i = field_index;
  FieldTransport ft{tc, i, t.field_names[i], t.splitting[i], t.equation_form[i], t.horizontal_monotone[i],
                    t.vertical_monotone[i], t.ffsl_vertical_order[i], t.special_edges_monotone[i], t.log_space[i],
                    t.reversible[i], t.enforce_min_value[i], t.min_value[i]};
  ft.horizontal_method = t.horizontal_method[i];
  ft.vertical_method = t.vertical_method[i];
  if ((ft.horizontal_method != 1 && ft.horizontal_method != 2 && ft.horizontal_method != 3) ||
      (ft.vertical_method != 1 && ft.vertical_method != 2 && ft.vertical_method != 3))
    throw std::runtime_error("gungho_model port: split transport is ported for method-of-lines and FFSL steps only");
  // transport_metadata%update_metadata: the earlier outer iterations of the
  // semi-implicit scheme transport more simply.
  if (t.si_outer_transport != "none" && tc.outer > 0 && tc.outer < tc.model.settings.outer_iterations &&
      ft.name != t.dry_field_name) {
    const int monotone_strict = 4, monotone_qm_pos = 7, monotone_none = 1, split_ffsl = 2, split_sl = 3;
    if (t.si_outer_transport == "advective" || t.si_outer_transport == "horizontal_sl") {
      ft.equation_form = 2;
      if (ft.horizontal_method == split_ffsl) {
        ft.horizontal_method = split_sl;
        if (ft.horizontal_monotone == monotone_qm_pos) ft.horizontal_monotone = monotone_strict;
      }
      if (t.si_outer_transport == "advective" && ft.vertical_method == split_ffsl) {
        ft.vertical_method = split_sl;
        if (ft.vertical_monotone == monotone_qm_pos) ft.vertical_monotone = monotone_strict;
      }
    } else if (t.si_outer_transport == "no_mono") {
      ft.horizontal_monotone = monotone_none;
      ft.vertical_monotone = monotone_none;
    }
  }
  ft.field_n = field_n;
  const int num_split_steps = get_num_split_steps(ft.splitting);
  ft.fluxes.assign(num_split_steps, Field());
  // split_transport_control
  Field field_tmp(field_n.fs_ptr(), "field_tmp");
  builtins::setval_X(field_tmp, field_n);
  for (ft.split_step = 1; ft.split_step <= num_split_steps; ++ft.split_step) {
    ffsl_control(ft, field_np1, field_tmp);
    if (ft.split_step < num_split_steps) builtins::setval_X(field_tmp, field_np1);
  }
}


// ---------------------------------------------------------------------------
// lipschitz_diag_alg_mod (debug diagnostics)
// ---------------------------------------------------------------------------

namespace {

std::string fortran_f(const r_def value, const int width, const int digits) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%*.*f", width, digits, value);
  return buf;
}

std::string splitting_name(const int splitting) {
  switch (splitting) {
    case splitting_none: return "None";
    case splitting_strang_vhv: return "Strang VHV";
  }
  return "Unknown";
}

}  // namespace

void print_field_min_max(const Field& f, const std::string& name, const LogLevel level) {
  if (!Logger::instance().at_level(level)) return;
  r_def fmin, fmax;
  builtins::field_min_max(f, fmin, fmax);
  // print_field_stats_alg also prints where the extremes are when they leave
  // its range ([-0.5, 0.5] for Lipschitz numbers); that part is not ported.
  log_event("Field Min/max " + name + " = " + fortran_f(fmin, 16, 8) + " " + fortran_f(fmax, 16, 8), level);
}

void print_field_stats(Model& model, const Field& f, const std::string& name, const LogLevel level,
                       const r_def printmin, const r_def printmax) {
  if (!Logger::instance().at_level(level)) return;
  r_def fmin, fmax;
  builtins::field_min_max(f, fmin, fmax);
  log_event("Field Min/max " + name + " = " + fortran_f(fmin, 16, 8) + " " + fortran_f(fmax, 16, 8), level);
  if (!(fmin <= printmin || fmax >= printmax)) return;
  const FsKind kind = f.fs().kind();
  if (kind != FsKind::Wtheta && kind != FsKind::W3)
    throw std::runtime_error("gungho_model port: field statistics beyond the print range are ported for Wtheta and W3 only");
  const Coordinates& c = model.coordinates;
  const bool planar = !f.fs().mesh().is_spherical();
  if (!planar && (c.transform.xyz || c.transform.to_stretch))
    throw std::runtime_error("gungho_model port: field statistics are ported for native coordinates only");
  // pre_print_field_stats_alg: latitude and longitude at the cell centres of
  // the 2D mesh (compute_latlon_code; its coordinates have zero height).
  const auto fs2d = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W3);
  std::array<Field, 12> st;  // max_lev, min_lev, max_excess, min_excess, max_count, min_count, lats, lons, heights
  for (Field& g : st) {
    g = Field(fs2d, "field_stats");
    builtins::setval_c(g, 0.0);
  }
  for (const Field& g : c.chi) ops::exchange_if_dirty(g);
  const auto host = [](const Field& g) {
    const auto m = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), g.data());
    return std::vector<r_def>(m.data(), m.data() + m.extent(0));
  };
  const std::vector<r_def> chi1 = host(c.chi[0]), chi2 = host(c.chi[1]), pid = host(c.panel_id), fv = host(f);
  const std::vector<r_def> height = host(kind == FsKind::Wtheta ? model.height_wth : model.height_w3);
  const FunctionSpace& wx = c.chi[0].fs();
  const FunctionSpace& fs = f.fs();
  std::vector<std::array<r_def, 3>> centre = {fs2d->nodal_coords(0)};
  const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(centre, false));
  std::array<std::vector<r_def>, 12> v;
  for (auto& x : v) x.assign(fs2d->undf(), 0.0);
  const int k_max = fs.ndf() == 2 ? fs.nlayers() : fs.nlayers() - 1;
  const r_def radius = c.transform.scaled_radius;
  for (int cell = 0; cell < fs.mesh().last_edge_cell(); ++cell) {
    r_def a = 0.0, b = 0.0, h = 0.0;
    for (int df = 0; df < wx.ndf(); ++df) {
      a = a + chi1[wx.dofmap_host(cell, df)] * basis(0, df, 0);
      b = b + chi2[wx.dofmap_host(cell, df)] * basis(0, df, 0);
      h = h + 0.0 * basis(0, df, 0);
    }
    const int ipanel = static_cast<int>(pid[c.panel_id.fs().dofmap_host(cell, 0)]);
    r_def x, y, z, lon, lat, r;
    if (planar) {  // compute_latlon: the namelist's f_lat and f_lon everywhere
      lat = model.settings.f_lat;
      lon = model.settings.f_lon;
    } else if (c.transform.lonlat) {
      kernels::chi2llr(c.transform, a, b, h, ipanel, lon, lat, r);
    } else {
      coords::alphabetar2xyz(a, b, h + radius, ipanel, x, y, z);
      idealised::xyz2llr(x, y, z, lon, lat, r);
    }
    const int d2 = fs2d->dofmap_host(cell, 0), d3 = fs.dofmap_host(cell, 0);
    for (int k = 0; k <= k_max; ++k) {
      if (fv[d3 + k] >= printmax) v[2][d2] = v[2][d2] + 1.0;
      if (fv[d3 + k] <= printmin) v[3][d2] = v[3][d2] + 1.0;
    }
    for (int k = 0; k <= k_max; ++k)
      if (fv[d3 + k] >= fmax) {
        v[0][d2] = k; v[6][d2] = lat; v[8][d2] = lon; v[10][d2] = height[d3 + k]; v[4][d2] = 1.0;
        break;
      }
    for (int k = 0; k <= k_max; ++k)
      if (fv[d3 + k] <= fmin) {
        v[1][d2] = k; v[7][d2] = lat; v[9][d2] = lon; v[11][d2] = height[d3 + k]; v[5][d2] = 1.0;
        break;
      }
  }
  const Field ones(fs2d, "ones");
  builtins::setval_c(ones, 1.0);
  std::array<r_def, 12> sum;
  for (int i = 0; i < 12; ++i) {
    const auto m = Kokkos::create_mirror_view(st[i].data());
    for (std::size_t j = 0; j < v[i].size(); ++j) m(j) = v[i][j];
    Kokkos::deep_copy(st[i].data(), m);
    sum[i] = builtins::X_innerproduct_Y(st[i], ones);  // sum_X
  }
  // post_print_field_stats_alg
  const auto i16 = [](const r_def x) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%16d", static_cast<int>(x));
    return std::string(buf);
  };
  const auto es = [](const r_def x) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%16.8E", x);
    return std::string(buf);
  };
  log_event("   excess count = " + i16(sum[3]) + " " + i16(sum[2]), level);
  log_event("   degeneracy = " + i16(sum[5]) + " " + i16(sum[4]), level);
  r_def gmin_count = sum[5], gmax_count = sum[4];
  if (static_cast<int>(gmin_count) == 0) gmin_count = 1.0;
  if (static_cast<int>(gmax_count) == 0) gmax_count = 1.0;
  log_event("     at level = " + i16(sum[1] / gmin_count) + " " + i16(sum[0] / gmax_count), level);
  log_event("    at height = " + es(sum[11] / gmin_count) + " " + es(sum[10] / gmax_count), level);
  const r_def r2d = 180.0 / PI;
  log_event("  at latitude = " + fortran_f(r2d * sum[7] / gmin_count, 16, 8) + " " +
                fortran_f(r2d * sum[6] / gmax_count, 16, 8),
            level);
  log_event(" at longitude = " + fortran_f(r2d * sum[9] / gmin_count, 16, 8) + " " +
                fortran_f(r2d * sum[8] / gmax_count, 16, 8),
            level);
}

void lipschitz_diag(Model& model, const int splitting, const Field& wind, const r_def dt, const LogLevel level) {
  // lipschitz_computation_alg: the Lipschitz number of each direction (on
  // lowest-order W3, whatever the element order).
  const auto w3_0 = model.spaces.get_fs(model.meshes.prime, 0, 0, FsKind::W3);
  const Field lx(w3_0, "lipschitz_x"), ly(w3_0, "lipschitz_y"), lz(w3_0, "lipschitz_z");
  if (model.k_h > 0 || model.k_v > 0) {
    for (const Field* f : {&lx, &ly, &lz}) builtins::setval_c(*f, 0.0);
    log_event("Lipschitz number computation is only available for element_order_h=0 and element_order_v=0");
  } else {
    const Field& detj = get_detj_at_w3(model);
    const Field hori(model.fs(FsKind::W2H), "wind_w2h"), vert(model.fs(FsKind::W2V), "wind_w2v");
    builtins::setval_c(hori, 0.0);
    builtins::setval_c(vert, 0.0);
    split_w2_field_ffsl(model, hori, vert, wind);
    fv_difference(lx, hori, Difference::x);
    fv_difference(ly, hori, Difference::y);
    fv_difference(lz, vert, Difference::z);
    for (const Field* f : {&lx, &ly, &lz}) {
      builtins::inc_X_divideby_Y(*f, detj);
      builtins::inc_a_times_X(dt, *f);
    }
  }
  print_field_min_max(lx, "lipschitz_x", level);
  print_field_min_max(ly, "lipschitz_y", level);
  print_field_min_max(lz, "lipschitz_z", level);

  // lipschitz_splitting_alg: the Lipschitz numbers accumulated through the
  // split steps (all but the last).
  const Field ls(model.fs(FsKind::W3), "lipschitz_s"), lsx(model.fs(FsKind::W3), "lipschitz_sx"),
      lsy(model.fs(FsKind::W3), "lipschitz_sy");
  builtins::setval_c(ls, 0.0);
  log_event("Transport: Lipschitz diagnostics for splitting " + splitting_name(splitting), level);
  for (int step = 1; step <= get_num_split_steps(splitting) - 1; ++step) {
    const r_def time_factor = get_splitting_factor(splitting, step);
    const std::string n = std::to_string(step);
    if (get_splitting_direction(splitting, step) == Direction::h) {
      builtins::aX_plus_bY(lsx, 1.0, ls, time_factor, lx);
      builtins::aX_plus_bY(lsy, 1.0, ls, time_factor, ly);
      builtins::inc_X_plus_bY(ls, time_factor, lx);
      builtins::inc_X_plus_bY(ls, time_factor, ly);
      print_field_min_max(lsx, "lipschitz_sx" + n, level);
      print_field_min_max(lsy, "lipschitz_sy" + n, level);
      print_field_min_max(ls, "lipschitz_s" + n, level);
    } else {
      builtins::inc_X_plus_bY(ls, time_factor, lz);
      print_field_min_max(ls, "lipschitz_s" + n, level);
    }
  }
}


// Port of the moist source term in theta_transport_alg (theta_moist_source
// with the shifted mesh, dry theta variable): theta scaled by the effect of
// the moist heat capacities on the divergence of the transporting wind
// (theta_moist_source_code, applied dof by dof).
void theta_moist_source(FfslTransport& tc, const Field& theta, const std::array<Field, 6>& mr) {
  Model& model = tc.model;
  const Settings& s = model.settings;
  const auto sh_w2 = mesh_fs(model, 1, FsKind::W2), sh_w3 = mesh_fs(model, 1, FsKind::W3);
  const Field wind_shifted(sh_w2, "wind_shifted");
  builtins::setval_c(wind_shifted, 0.0);
  consist_w2_to_sh(model, wind_shifted, tc.transporting_wind);
  const Field div_u(sh_w3, "div_u");
  fv_divergence_3d_ffsl(div_u, wind_shifted, mesh_detj(model, 1));
  {
    const int c = trdump_call("fv_divergence_3d.4");
    trdump("fv_divergence_3d.4", c, "in", "wind_shifted_data", wind_shifted);
    trdump("fv_divergence_3d.4", c, "in", "prime_wind", tc.transporting_wind);
    trdump("fv_divergence_3d.4", c, "in", "detj_at_w3_data", mesh_detj(model, 1));
    trdump("fv_divergence_3d.4", c, "out", "div_u_rtran_data", div_u);
  }
  const r_def dt = tc.dt_substep * tc.num_substeps;
  // The Fortran's module constants for the water species.
  constexpr r_def Rv = gas_constant_h2o, cpv = 1850.0, cl = 4180.0, ci = 2100.0;
  // div_u is on the shifted W3, with Wtheta's dof numbering.
  psy::invoke(ffsl_k::theta_moist_source_kernel{Rv, cpv, cl, ci}, theta, div_u.viewed_on(theta.fs_ptr()),
              mr[imr_v], mr[imr_cl], mr[imr_r], mr[imr_ci], mr[imr_s], mr[imr_g], dt, s.cp, s.rd);
}


Field obtain_shifted_rho(Model& model, const Field& rho) {
  const Field out(mesh_fs(model, 1, FsKind::W3), "rho_shifted");
  psy::invoke(ffsl_k::apply_w3_to_sh_w3_kernel{}, out, rho, mesh_detj_fv(model, 1), mesh_detj_fv(model, 0));
  return out;
}

// Port of solver_moist_correction_alg (solver_moisture_conservation): the
// transported mixing ratios corrected so that, with the solver's dry mass
// flux, each is conserved: an upwind flux of rho*m on the shifted mesh,
// limited so no cell loses more than it holds, then m = (rho*m - div)/rho_np1,
// clipped at zero. Host loops in the Fortran's cell order.
void solver_moist_correction(Model& model, const std::array<Field, 6>& mr, const Field& rho_np1, const Field& rho_star,
                             const Field& dry_flux) {
  const auto sh_w3 = mesh_fs(model, 1, FsKind::W3), sh_w2 = mesh_fs(model, 1, FsKind::W2);
  const Field& volume = mesh_detj_fv(model, 1);
  const Field& detj_prime = mesh_detj_fv(model, 0);
  // obtain_shifted_rho (apply_w3_to_sh_w3_code)
  const auto shifted_rho = [&](const Field& prime) {
    const Field out(sh_w3, "rho_shifted");
    psy::invoke(ffsl_k::apply_w3_to_sh_w3_kernel{}, out, prime, volume, detj_prime);
    return out;
  };
  const Field rho_star_sh = shifted_rho(rho_star), rho_np1_sh = shifted_rho(rho_np1);
  const Field dry_sh(sh_w2, "dry_flux_shifted");
  builtins::setval_c(dry_sh, 0.0);
  consist_w2_to_sh(model, dry_sh, dry_flux);
  const int nummr_to_transport = model.settings.transport.nummr_to_transport;
  for (int i = 0; i < nummr_to_transport; ++i) {
    const Field rho_x_star(sh_w3, "rho_X_star");
    // mr is on Wtheta; the Fortran passes it beside shifted-mesh W3 fields (same dof numbering)
    builtins::X_times_Y(rho_x_star, rho_star_sh, mr[i].viewed_on(sh_w3));
    const Field tracer_flux(sh_w2, "tracer_flux");
    builtins::setval_c(tracer_flux, 0.0);
    psy::invoke(ffsl_k::upwind_tracer_flux_kernel{}, tracer_flux, dry_sh, mr[i].viewed_on(sh_w3));
    psy::invoke(ffsl_k::flux_limiter_kernel{}, tracer_flux, rho_x_star, volume);
    const Field inc(sh_w3, "rho_X_inc"), rho_x_np1(sh_w3, "rho_X_np1");
    fv_divergence_3d_ffsl(inc, tracer_flux, volume);
    builtins::X_minus_Y(rho_x_np1, rho_x_star, inc);
    builtins::X_divideby_Y(mr[i].viewed_on(sh_w3), rho_x_np1, rho_np1_sh);
    builtins::inc_max_aX(0.0, mr[i]);
  }
  if (model.settings.physics.write_conservation_diag) moisture_conservation(model, rho_np1, mr, "After solver_correction");
}

void apply_viscosity(Model& model, const Field& theta, const Field& u, const r_def mu, const r_def dt) {
  log_event("Applying Viscosity");
  // get_dx_at_w2: the cell's extent across each face, det J over the face's area.
  FfslState& st = state(model);
  if (!st.dx_at_w2.is_initialised()) {
    st.dx_at_w2 = Field(u.fs_ptr(), "dx_at_w2");
    builtins::X_divideby_Y(st.dx_at_w2, get_detj_at_w2(model), compute_da_at_w2(model));
  }
  const Field& dx_at_w2 = st.dx_at_w2;
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  const Field du(u.fs_ptr(), "du"), dtheta(theta.fs_ptr(), "dtheta");
  builtins::setval_c(du, 0.0);
  // tracer_viscosity_code (ffsl_k::tracer_viscosity_kernel)
  psy::invoke(ffsl_k::tracer_viscosity_kernel{}, dtheta, psy::stencil(theta, 1), dx_at_w2, mu);
  // momentum_viscosity_code (owned cells; each shared face from the cell its
  // face selectors give it to)
  psy::invoke(ffsl_k::momentum_viscosity_kernel{}, du, psy::stencil(u, 1), psy::stencil(dx_at_w2, 1),
              psy::read_only(c.face_selector_ew, *c.w3_2d), psy::read_only(c.face_selector_ns, *c.w3_2d), mu);
  builtins::inc_X_plus_bY(theta, dt, dtheta);  // theta = theta + dt dtheta
  builtins::inc_X_plus_bY(u, dt, du);
}

void hori_wt_update(Model& model, const Field& u_grad_f, const Field& wind_h, const Field& field);  // transport.cpp

Field consistent_wind(Model& model, const Field& wind_n, const Field& wind_np1, const Stepper stepper) {
  const NamelistTransport& t = model.settings.transport;
  log_event("Computing consistent vertical wind...");
  const bool mol_theta = t.horizontal_method[t.index_of("potential_temperature")] == 1;
  const Field wind_adv(wind_n.fs_ptr(), "wind_adv");
  if (stepper == Stepper::siqn || stepper == Stepper::tr)
    builtins::aX_plus_bY(wind_adv, 0.5, wind_n, 0.5, wind_np1);
  else
    builtins::setval_X(wind_adv, wind_np1);
  const Field wind_h(model.fs(FsKind::W2H), "wind_h"), wind_v(model.fs(FsKind::W2V), "wind_v");
  split_w2_field_ffsl(model, wind_h, wind_v, wind_adv);

  // horizontal_cubic_sl_metric_code: the horizontal advection of height
  // (theta_metrics) by upwind cubic reconstruction, on a depth-2 2D cross.
  constexpr int stencil_depth = 2;
  const Field& z = model.height_wth;
  const Field inc(z.fs_ptr(), "chi3_inc");
  builtins::setval_c(inc, 0.0);
  if (mol_theta) {
    // hori_wt_update_alg: the method-of-lines horizontal advection of height,
    // on r_tran copies of the wind and height (real_to_real_x over the
    // annexed dofs); the copies, not wind_h, are exchanged.
    ops::exchange_if_dirty(z);
    const Field wind_h_r_tran(wind_h.fs_ptr(), "wind_h_r_tran");
    builtins::setval_X(wind_h_r_tran, wind_h);
    hori_wt_update(model, inc, wind_h_r_tran, z);
  } else {
    psy::invoke(ffsl_k::horizontal_cubic_sl_metric_kernel{stencil_depth + 1}, inc, psy::stencil(z, stencil_depth), wind_h);
  }

  // consistent_wind_code: w += (u . grad z - theta_metrics) / dz at interior levels.
  if (wind_adv.fs().nlayers() + 1 > ffsl_k::consistent_wind_kernel::max_layers)
    throw std::runtime_error("consistent_wind: too many layers");
  psy::invoke(ffsl_k::consistent_wind_kernel{}, wind_v, wind_adv, inc, model.coordinates.chi[2]);
  combine_w2_field_ffsl(model, wind_adv, wind_h, wind_v);
  log_event("Recomputing transport controller with consistent wind...");
  return wind_adv;
}

const Field& rmultiplicity_w2h(Model& model, const int m) { return rmultiplicity_w2h_impl(model, m); }
void w3_to_w2_average(const Field& w2, const Field& w3, const Field& rmult) { w3_to_w2_average_impl(w2, w3, rmult); }

// Port of hori_mass_matrix_solver_alg (sci_hori_mass_matrix_solver_alg_mod): the
// horizontal part of field is solved with the W2h mass matrix, the vertical
// part is that of vert_field_solve (zero without one). field_solve and
// vert_field_solve may be the same field.
void hori_mass_matrix_solver_alg(Model& model, const Field& field_solve, const Field& field, const Field* vert_field_solve) {
  const auto w2h_fs = mesh_fs(model, 0, FsKind::W2H), w2v_fs = mesh_fs(model, 0, FsKind::W2V);
  const Field hori_field(w2h_fs, "hori_field"), hori_field_solve(w2h_fs, "hori_field_solve"), vert_field(w2v_fs, "vert_field");
  builtins::setval_c(hori_field, 0.0);
  builtins::setval_c(hori_field_solve, 0.0);
  builtins::setval_c(vert_field, 0.0);
  split_w2_field_ffsl(model, hori_field, vert_field, field);
  mass_matrix_solver_alg(*model.constants, model.settings.solver, hori_field_solve, hori_field);
  const Field vert_part(w2v_fs, "vert_part");
  builtins::setval_c(vert_part, 0.0);
  if (vert_field_solve) {
    const Field hori_part(w2h_fs, "hori_part");
    builtins::setval_c(hori_part, 0.0);
    split_w2_field_ffsl(model, hori_part, vert_part, *vert_field_solve);
  }
  combine_w2_field_ffsl(model, field_solve, hori_field_solve, vert_part);
}

}  // namespace gungho_model
