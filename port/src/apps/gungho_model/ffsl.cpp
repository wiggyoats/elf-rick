// See ffsl.hpp.
#include "apps/gungho_model/ffsl.hpp"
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
  Field dx_at_w2;  // get_dx_at_w2 (prime mesh), for viscosity
  std::map<const void*, std::array<Field, 4>> fourth_dl_dz;
  std::map<const void*, std::array<Field, 6>> third_dl_dz;  // dla 1..3, dlb 1..3
  std::array<lfric::FieldT<int>, 4> panel_edge_fields;  // panel_edge_dist as fields on 2D W3 (W, E, S, N)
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

  // Panel edge distances (panel_edge_dist_code), owned cells.
  {
    const Field& panel_id = model.coordinates.panel_id;
    if (&panel_id.fs().mesh() != &mesh) throw std::runtime_error("get_ffsl_mesh_constants: panel_id is not on the 2D mesh");
    ops::exchange_if_dirty(panel_id);
    const auto pid = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), panel_id.data());
    std::array<std::vector<int>, 4> dist;
    for (auto& d : dist) d.assign(w3.undf(), 0);
    const int ncells_global = mesh.local_mesh().ncells_global;
    int stencil_extent = max_halo_depth;
    const int ncolumns_1d = static_cast<int>(std::sqrt(static_cast<r_def>(ncells_global) / 6.0));
    if (ncolumns_1d < stencil_extent + 1) {
      log_event("Halo depth " + std::to_string(stencil_extent) + " is too long for this mesh", LogLevel::Warning);
      stencil_extent = ncolumns_1d;
    }
    const Stencil2D& s2 = panel_id.fs().stencil_cross2d(stencil_extent);
    const auto map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s2.dofmap);
    const auto sizes = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s2.size);
    const FunctionSpace& pfs = panel_id.fs();
    // Branches W, S, E, N; stored W, E, S, N.
    const int branch_of[4] = {face_W, face_E, face_S, face_N};
    for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
      const int ipanel = static_cast<int>(pid(pfs.dofmap_host(cell, 0)));
      const int out = w3.dofmap_host(cell, 0);
      for (int d = 0; d < 4; ++d) {
        const int branch = branch_of[d];
        const int n = sizes(cell, branch);
        const int ipanel_end = static_cast<int>(pid(map(cell, branch, n - 1, 0)));
        dist[d][out] = -FAR_AWAY;
        if (ipanel != ipanel_end) {
          for (int j = 2; j <= n; ++j)
            if (static_cast<int>(pid(map(cell, branch, j - 1, 0))) == ipanel_end) {
              dist[d][out] = j - 1;
              break;
            }
        }
      }
    }
    for (int d = 0; d < 4; ++d) {
      st.panel_edge_fields[d] = lfric::FieldT<int>(c.w3_2d, "panel_edge_dist");
      c.panel_edge_dist[d] = st.panel_edge_fields[d].data();
      Kokkos::deep_copy(c.panel_edge_dist[d], to_view(dist[d], "panel_edge_dist"));
      // Kernels read them through stencils from halo cells: the owners' values.
      w3.halo_routing(max_halo_depth).exchange(c.panel_edge_dist[d]);
      st.panel_edge_fields[d].set_clean(max_halo_depth);
    }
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

void exchange_to(const Field& f, const int depth) {
  if (f.is_dirty(depth)) f.halo_exchange(depth);
}

// Port of split_w2_field_kernel with face selectors: the horizontal and
// vertical parts of a W2 field.
void split_w2_field_ffsl(Model& model, const Field& uv, const Field& w, const Field& uvw) {
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  const auto h = uv.data(), v = w.data();
  const kernels::ConstData full = uvw.data();
  const kernels::Dofmap map_w2 = uvw.fs().dofmap(), map_w2h = uv.fs().dofmap(), map_w2v = w.fs().dofmap(),
                        map_2d = c.w3_2d->dofmap();
  const auto sel_ew = c.face_selector_ew, sel_ns = c.face_selector_ns;
  const int nlayers = uvw.fs().nlayers();
  const Mesh& mesh = uvw.fs().mesh();
  psy::for_each_cell_coloured(
      "split_w2_field", mesh, mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ew = sel_ew(map_2d(cell, 0)), ns = sel_ns(map_2d(cell, 0));
        const int first[2] = {face_W, face_S}, second[2] = {face_E, face_N};
        const int sel[2] = {ew, ns};
        for (int d = 0; d < 2; ++d) {
          // abs(selector) faces, starting from the second if it is negative.
          for (int i = 1; i <= Kokkos::abs(sel[d]); ++i) {
            const int df = (i - Kokkos::min(0, sel[d])) == 1 ? first[d] : second[d];
            for (int k = 0; k < nlayers; ++k) h(map_w2h(cell, df) + k) = full(map_w2(cell, df) + k);
          }
        }
        for (int k = 0; k <= nlayers; ++k) v(map_w2v(cell, 0) + k) = full(map_w2(cell, 4) + k);
      });
  uv.set_dirty();
  w.set_dirty();
}

// Ports of fv_difference_{z,2d,x,y}_code: the net flux out of each cell.
enum class Difference { z, d2, x, y };
void fv_difference(const Field& difference, const Field& flux, const Difference which) {
  switch (which) {
    case Difference::z: psy::invoke(ffsl_k::fv_difference_z_kernel{}, difference, flux); break;
    case Difference::d2: psy::invoke(ffsl_k::fv_difference_2d_kernel{}, difference, flux); break;
    case Difference::x: psy::invoke(ffsl_k::fv_difference_x_kernel{}, difference, flux); break;
    case Difference::y: psy::invoke(ffsl_k::fv_difference_y_kernel{}, difference, flux); break;
  }
}

// Port of vert_dep_dist_ffsl_code (ffsl_k::vert_dep_dist_ffsl_kernel).
void vert_dep_dist_ffsl(const Field& dep_dist, const Field& frac_flux, const Field& flux, const Field& mass) {
  psy::invoke(ffsl_k::vert_dep_dist_ffsl_kernel{}, dep_dist, frac_flux, flux, mass);
}


// Port of crosses_rotated_panel_edge. `direction` is W (x) or S (y).
KOKKOS_INLINE_FUNCTION bool crosses_rotated_panel_edge(const int edge_dist_left, const int edge_dist_right,
                                                       const int extent_size, const int panel_id,
                                                       const int direction) {
  bool consider_left = edge_dist_left > 0 && edge_dist_left < extent_size + 1;
  bool consider_right = edge_dist_right > 0 && edge_dist_right < extent_size + 1;
  consider_left = consider_left && Kokkos::abs(rotated_panel_neighbour(panel_id, direction)) > 0;
  consider_right = consider_right && Kokkos::abs(rotated_panel_neighbour(panel_id, direction + 2)) > 0;
  return consider_left || consider_right;
}

}  // namespace

// ---------------------------------------------------------------------------
// Horizontal FFSL departure distances (calc_ffsl_hori_dep_pts on the cubed
// sphere: hori_dep_dist_ffsl_sphere_code and its 1D parts)
// ---------------------------------------------------------------------------

namespace {

// One direction of hori_dep_dist_ffsl_sphere_code (or, with `spherical`
// false, hori_dep_dist_ffsl_1d). rel indices run -extent_l..extent_r;
// stencil_map[rel + max_extent] is the W3 dof of that column.
KOKKOS_INLINE_FUNCTION void hori_dep_dist_1d(
    const int cell, const int nlayers, const bool x_direction, const bool spherical, const kernels::Data& dep_dist,
    const kernels::Data& frac_ref_flux, const kernels::ConstData& ref_flux, const kernels::ConstData& ref_mass,
    const kernels::ConstData& ref_mass_swapped, const int extent_l, const int extent_r, const int* stencil_map,
    const int max_extent, const Kokkos::View<int*>& dep_lowest_k, const Kokkos::View<int*>& dep_highest_k,
    const int ipanel, const int panel_edge_dist_l, const int panel_edge_dist_r, const int face_selector,
    const int ndep, const kernels::Dofmap& map_w2h, const kernels::Dofmap& map_depk) {
  constexpr int maxl = 512;
  const int local_dofs[2] = {x_direction ? face_W : face_S, x_direction ? face_E : face_N};
  const r_def direction = x_direction ? 1.0 : -1.0;
  const int ndep_half = (ndep - 1) / 2;
  int rot_edge_dist_l = -FAR_AWAY, rot_edge_dist_r = FAR_AWAY;
  if (spherical) {
    if (Kokkos::abs(rotated_panel_neighbour(ipanel, local_dofs[0])) > 0) rot_edge_dist_l = -Kokkos::abs(panel_edge_dist_l);
    if (Kokkos::abs(rotated_panel_neighbour(ipanel, local_dofs[1])) > 0) rot_edge_dist_r = Kokkos::abs(panel_edge_dist_r);
  }
  const auto smap = [&](const int rel) { return stencil_map[rel + max_extent]; };
  int sign_flux[maxl], sign_switch[maxl], running_num_cells[maxl], int_cell_switch[maxl];
  r_def running_int_flux[maxl], swept_mass[maxl];
  for (int df_idx = 1; df_idx <= Kokkos::abs(face_selector); ++df_idx) {
    const int df = local_dofs[df_idx - Kokkos::min(0, face_selector) - 1];
    const int dof_offset = (df == face_W || df == face_S) ? 0 : 1;
    const int w2h_idx = map_w2h(cell, df);
    const int depk_idx = map_depk(cell, df) * ndep + ndep_half;
    for (int k = 0; k < nlayers; ++k) {
      sign_flux[k] = static_cast<int>(Kokkos::copysign(1.0, direction * ref_flux(w2h_idx + k)));
      running_num_cells[k] = 0;
      running_int_flux[k] = 0.0;
    }
    for (int stencil_sign = -1; stencil_sign <= 1; stencil_sign += 2) {
      const int sign_offset_k = (1 - stencil_sign) / 2;
      const int stencil_max_k =
          sign_offset_k * (extent_r + 1 - dof_offset) + (1 - sign_offset_k) * (extent_l + dof_offset);
      for (int k = 0; k < nlayers; ++k) swept_mass[k] = 0.0;
      int k_low = 0, k_high = nlayers - 1;
      for (int j = 1; j <= stencil_max_k; ++j) {
        const int rel_idx_k =
            Kokkos::min(extent_r, Kokkos::max(-extent_l, dof_offset - (j - 1) * stencil_sign + sign_offset_k - 1));
        const kernels::ConstData& mass =
            (rel_idx_k < rot_edge_dist_l + 1 || rel_idx_k > rot_edge_dist_r - 1) ? ref_mass_swapped : ref_mass;
        const int col_idx = smap(rel_idx_k);
        int any_int = 0;
        for (int k = k_low; k <= k_high; ++k) {
          sign_switch[k] = Kokkos::abs((sign_flux[k] + stencil_sign) / 2);
          const int sgn = running_num_cells[k] + 2 - j >= 0 ? 1 : -1;
          const int fits = static_cast<int>(
              Kokkos::copysign(1.0, Kokkos::fabs(ref_flux(w2h_idx + k)) - swept_mass[k] - mass(col_idx + k)));
          int_cell_switch[k] = sign_switch[k] * Kokkos::abs((sgn + 1) / 2) * Kokkos::abs((fits + 1) / 2);
        }
        for (int k = k_low; k <= k_high; ++k) {
          swept_mass[k] = swept_mass[k] + sign_switch[k] * mass(col_idx + k);
          running_int_flux[k] = running_int_flux[k] + int_cell_switch[k] * mass(col_idx + k);
          running_num_cells[k] = running_num_cells[k] + int_cell_switch[k];
          any_int = Kokkos::max(any_int, int_cell_switch[k]);
        }
        const int depk_idx_l = depk_idx + rel_idx_k;
        if (any_int > 0) {
          const int k_low_prev = k_low, k_high_prev = k_high;
          for (int k = k_low_prev; k <= k_high_prev; ++k)
            if (int_cell_switch[k] == 1) {
              k_low = k;
              break;
            }
          for (int k = k_high_prev; k >= k_low_prev; --k)
            if (int_cell_switch[k] == 1) {
              k_high = k;
              break;
            }
          dep_lowest_k(depk_idx_l) = k_low;
          dep_highest_k(depk_idx_l) = k_high;
        } else {
          dep_lowest_k(depk_idx_l) = 0;
          dep_highest_k(depk_idx_l) = -1;
          break;
        }
      }
    }
    int min_rounding = 1;
    for (int k = 0; k < nlayers; ++k) {
      const r_def frac_flux_tmp = sign_flux[k] * (Kokkos::fabs(ref_flux(w2h_idx + k)) - running_int_flux[k]);
      const int sign_offset = (1 - sign_flux[k]) / 2;
      const int rel_idx = Kokkos::min(
          extent_r, Kokkos::max(-extent_l, dof_offset - running_num_cells[k] * sign_flux[k] + sign_offset - 1));
      const int stencil_max = sign_offset * (extent_r + 1 - dof_offset) + (1 - sign_offset) * (extent_l + dof_offset);
      const int sa = rel_idx - rot_edge_dist_l - 1 >= 0 ? 1 : -1, sb = rot_edge_dist_r - rel_idx - 1 >= 0 ? 1 : -1;
      const int swap_switch = 1 - (1 + sa) * (1 + sb) / 4;
      const int col_idx = smap(rel_idx);
      r_def frac_dep_dist = 0.0;
      if (running_num_cells[k] < stencil_max && swap_switch == 0)
        frac_dep_dist = frac_flux_tmp / ref_mass(col_idx + k);
      else if (running_num_cells[k] < stencil_max)
        frac_dep_dist = frac_flux_tmp / ref_mass_swapped(col_idx + k);
      dep_dist(w2h_idx + k) = direction * (static_cast<r_def>(sign_flux[k] * running_num_cells[k]) + frac_dep_dist);
      const int rounding_factor =
          1 + Kokkos::abs(running_num_cells[k]) - Kokkos::abs(static_cast<int>(dep_dist(w2h_idx + k)));
      min_rounding = Kokkos::min(min_rounding, rounding_factor);
      frac_ref_flux(w2h_idx + k) = direction * rounding_factor * frac_flux_tmp;
      swept_mass[k] = static_cast<r_def>(rounding_factor);  // kept for the pass below
    }
    if (min_rounding == 0) {
      for (int k = 0; k < nlayers; ++k) {
        if (static_cast<int>(swept_mass[k]) != 0) continue;
        const int sign_offset = (1 - sign_flux[k]) / 2;
        const int rel_idx_k = Kokkos::min(
            ndep_half, Kokkos::max(-ndep_half, dof_offset - sign_flux[k] * (running_num_cells[k] + 1 - sign_offset)));
        const int depk_idx_l = depk_idx + rel_idx_k;
        if (k < dep_lowest_k(depk_idx_l)) dep_lowest_k(depk_idx_l) = k;
        if (k > dep_highest_k(depk_idx_l)) dep_highest_k(depk_idx_l) = k;
      }
    }
  }
}

}  // namespace

// Port of calc_ffsl_hori_dep_pts on the cubed sphere, with capped departure
// points.
void calc_ffsl_hori_dep_pts(Model& model, const Field& dep_dist, const Field& frac_flux, const DepK& dep_lowest_k,
                            const DepK& dep_highest_k, const Field& ref_flux, const Field& mass_x,
                            const Field& mass_y, const int stencil_extent) {
  if (model.settings.transport.departure_horizontal_limit != "cap")
    throw std::runtime_error("gungho_model port: only capped horizontal departure points are ported");
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  builtins::setval_c(frac_flux, 0.0);
  builtins::setval_c(dep_dist, 0.0);
  Kokkos::deep_copy(dep_lowest_k.data, 0);
  Kokkos::deep_copy(dep_highest_k.data, -1);
  exchange_to(mass_x, stencil_extent);
  exchange_to(mass_y, stencil_extent);
  const Stencil2D& stx = mass_x.fs().stencil_cross2d(stencil_extent);
  const auto smap = stx.dofmap;
  const auto ssize = stx.size;
  const auto dep = dep_dist.data(), frac = frac_flux.data();
  const kernels::ConstData flux = ref_flux.data(), mx = mass_x.data(), my = mass_y.data();
  const kernels::Dofmap map_w2h = ref_flux.fs().dofmap(), map_depk = c.w2h_2d->dofmap(), map_2d = c.w3_2d->dofmap();
  const auto low = dep_lowest_k.data, high = dep_highest_k.data;
  const int ndep = dep_lowest_k.ndata, nlayers = ref_flux.fs().nlayers();
  const auto sel_ew = c.face_selector_ew, sel_ns = c.face_selector_ns;
  const auto ped = c.panel_edge_dist;
  const auto pid = model.coordinates.panel_id.data();
  const kernels::Dofmap map_pid = model.coordinates.panel_id.fs().dofmap();
  if (stencil_extent > 16) throw std::runtime_error("calc_ffsl_hori_dep_pts: stencil too wide");
  psy::for_each_cell(
      "hori_dep_dist_ffsl_sphere", ref_flux.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int p2 = map_2d(cell, 0);
        const int ipanel = static_cast<int>(pid(map_pid(cell, 0)));
        const int dist_W = ped[ped_W](map_pid(cell, 0)), dist_E = ped[ped_E](map_pid(cell, 0)),
                  dist_S = ped[ped_S](map_pid(cell, 0)), dist_N = ped[ped_N](map_pid(cell, 0));
        constexpr int maxs = 33;
        int map_x[maxs], map_y[maxs];
        const int me = stencil_extent;
        const int xl = ssize(cell, face_W) - 1, xr = ssize(cell, face_E) - 1;
        const int yl = ssize(cell, face_S) - 1, yr = ssize(cell, face_N) - 1;
        for (int i = -xl; i <= 0; ++i) map_x[i + me] = smap(cell, face_W, -i, 0);
        for (int i = 1; i <= xr; ++i) map_x[i + me] = smap(cell, face_E, i, 0);
        for (int i = -yl; i <= 0; ++i) map_y[i + me] = smap(cell, face_S, -i, 0);
        for (int i = 1; i <= yr; ++i) map_y[i + me] = smap(cell, face_N, i, 0);
        const bool sph_x = crosses_rotated_panel_edge(dist_W, dist_E, Kokkos::max(xl, xr), ipanel, face_W);
        hori_dep_dist_1d(cell, nlayers, true, sph_x, dep, frac, flux, mx, my, xl, xr, map_x, me, low, high, ipanel,
                         dist_W, dist_E, sel_ew(p2), ndep, map_w2h, map_depk);
        const bool sph_y = crosses_rotated_panel_edge(dist_S, dist_N, Kokkos::max(yl, yr), ipanel, face_S);
        hori_dep_dist_1d(cell, nlayers, false, sph_y, dep, frac, flux, my, mx, yl, yr, map_y, me, low, high, ipanel,
                         dist_S, dist_N, sel_ns(p2), ndep, map_w2h, map_depk);
      });
  dep_dist.set_dirty();
  frac_flux.set_dirty();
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
const Field& mesh_detj(Model& model, const int m) {
  if (m == 0) return get_detj_at_w3(model);
  Field& detj = state(model).detj[model.shifted.get()];
  if (!detj.is_initialised()) {
    detj = Field(mesh_fs(model, 1, FsKind::W3), "detj_at_w3_shifted");
    builtins::setval_c(detj, 0.0);
    ops::mm_diagonal(detj, model.shifted->constants->mass_matrix(FsKind::W3));
  }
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
    // consist_w2h_to_sh_w2h and consist_w2_to_sh_w2 write a continuous W2H / W2 field through
    // ANY_DISCONTINUOUS_SPACE_2 metadata, which psy::invoke refuses: still a hand loop.
    const auto out = sh.data();
    const kernels::ConstData in = prime.data();
    const kernels::Dofmap map_sh = sh.fs().dofmap(), map_p = prime.fs().dofmap();
    const int nl_sh = sh.fs().nlayers();
    const Mesh& mesh = sh.fs().mesh();
    builtins::setval_c(sh, 0.0);
    const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
    const auto sel_ew = c.face_selector_ew, sel_ns = c.face_selector_ns;
    const kernels::Dofmap map_2d = c.w3_2d->dofmap();
    const bool full_w2 = prime.fs().kind() == FsKind::W2;
    psy::for_each_cell(
        "consist_w2h_to_sh_w2h", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int ew = sel_ew(map_2d(cell, 0)), ns = sel_ns(map_2d(cell, 0));
          for (int j = 1; j <= Kokkos::abs(ew) + Kokkos::abs(ns); ++j) {
            const int df = face_from_face_selector(j, ew, ns);
            const int a = map_sh(cell, df), b = map_p(cell, df);
            out(a) = 0.5 * in(b);
            for (int k = 1; k <= nl_sh - 2; ++k) out(a + k) = 0.5 * in(b + k - 1) + 0.5 * in(b + k);
            out(a + nl_sh - 1) = 0.5 * in(b + nl_sh - 2);
          }
          // consist_w2_to_sh_w2_code: a full W2 field also has its vertical part.
          if (full_w2) {
            const int a = map_sh(cell, 4), b = map_p(cell, 4);
            for (int k = 1; k <= nl_sh - 1; ++k) out(a + k) = 0.5 * (in(b + k - 1) + in(b + k));
            out(a) = in(b);
            out(map_sh(cell, 5) + nl_sh - 1) = in(map_p(cell, 5) + nl_sh - 2);
          }
        });
    sh.set_dirty();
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
        default: throw std::runtime_error("FluxPrecomputations::ref_mass: 3D flux difference not ported");
      }
      builtins::X_minus_Y(rm, prev, increment);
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
    const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
    st.dep_lowest_k = {Kokkos::View<int*>("dep_lowest_k", c.w2h_2d->undf() * ndata), ndata};
    st.dep_highest_k = {Kokkos::View<int*>("dep_highest_k", c.w2h_2d->undf() * ndata), ndata};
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
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  st.dep_lowest_k_outer = {Kokkos::View<int*>("dep_lowest_k", c.w2h_2d->undf() * ndata), ndata};
  st.dep_highest_k_outer = {Kokkos::View<int*>("dep_highest_k", c.w2h_2d->undf() * ndata), ndata};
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
  psy::invoke(ffsl_k::height_continuous_kernel{}, height, c.chi, rmult);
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

// Port of ffsl_flux_z_nirvana_code with monotone_above = 1.
void ffsl_flux_z_nirvana(const Field& flux, const Field& frac_wind, const Field& dep_dist, const Field& field,
                         const ThirdDlDz& dl, const Field& dz, const Field& detj, const r_def dt, const int monotone,
                         const r_def min_val, const bool log_space) {
  const int nlayers = field.fs().nlayers();
  if (nlayers + 1 > ffsl_k::ffsl_flux_z_nirvana_kernel::max_layers || nlayers < 3)
    throw std::runtime_error("ffsl_flux_z_nirvana: unsupported number of layers");
  psy::invoke(ffsl_k::ffsl_flux_z_nirvana_kernel{}, flux, frac_wind, dep_dist, field, dl.dla, dl.dlb, dz, detj, dt,
              monotone, min_val, log_space, 1);
}

// Port of swift_inner_update_kernel: field_np1 = (field_n m_n - dt inc) / m_np1.
void swift_inner_update(const Field& field_np1, const Field& field_n, const Field& mass_np1, const Field& mass_n,
                        const Field& increment, const r_def dt) {
  psy::invoke(ffsl_k::swift_inner_update_kernel{}, field_np1, field_n, mass_np1, mass_n, increment, dt);
}

}  // namespace


// ---------------------------------------------------------------------------
// Horizontal FFSL flux with special panel-edge treatment
// (ffsl_flux_xy_special_edge_code, ffsl_flux_xy_1d) for order 1 (Nirvana)
// ---------------------------------------------------------------------------

namespace {

// Port of crosses_panel_edge with only_rotated = false. `direction` is the
// axis (1 x, 2 y); dof_L, dof_R are the cell's two faces along it.
KOKKOS_INLINE_FUNCTION bool crosses_panel_edge(const int edge_dist_left, const int edge_dist_right,
                                               const int extent_size, const int order, const int num_faces_to_check,
                                               const int dof_L, const int dof_R, const Kokkos::View<int*>& dep_highest_k,
                                               const int ndep, const int depk_base_L, const int depk_base_R) {
  bool cross = false;
  const bool consider_left = edge_dist_left > 0 && edge_dist_left < extent_size + 1;
  const bool consider_right = edge_dist_right > 0 && edge_dist_right < extent_size + 1;
  (void)dof_L;
  (void)dof_R;
  if (consider_left || consider_right) {
    int closest_edge;
    if (consider_left && consider_right)
      closest_edge = Kokkos::min(Kokkos::abs(edge_dist_left), Kokkos::abs(edge_dist_right));
    else if (consider_left)
      closest_edge = edge_dist_left;
    else
      closest_edge = edge_dist_right;
    if (closest_edge < order + 2) {
      cross = true;
    } else {
      if (consider_left) {
        const int max_int_dep_dist = -edge_dist_left + order + 1;
        if (dep_highest_k(depk_base_L + (ndep - 1) / 2 + max_int_dep_dist) > -1) cross = true;
        if (!cross && num_faces_to_check == 2)
          if (dep_highest_k(depk_base_R + (ndep - 1) / 2 + max_int_dep_dist) > -1) cross = true;
      }
      if (!cross && consider_right) {
        const int max_int_dep_dist = edge_dist_right - order - 1;
        if (dep_highest_k(depk_base_L + (ndep - 1) / 2 + max_int_dep_dist) > -1) cross = true;
        if (!cross && num_faces_to_check == 2)
          if (dep_highest_k(depk_base_R + (ndep - 1) / 2 + max_int_dep_dist) > -1) cross = true;
      }
    }
  }
  return cross;
}

// Arguments of one direction of the horizontal flux kernel.
struct Flux1dArgs {
  int cell, nlayers;
  bool x_direction;
  kernels::Data flux;
  kernels::ConstData field, field_swapped, mass, mass_swapped, dep_dist, frac_dry_flux;
  Kokkos::View<int*> dep_lowest_k, dep_highest_k;
  int extent_l, extent_r, max_extent;
  const int* stencil_map;      // [rel + max_extent]: W3 dof
  const int* stencil_map_pid;  // [rel + max_extent]: 2D W3 dof (panel_edge_dist)
  int ipanel, face_selector, ndep, monotone, edge_monotone;
  r_def min_val, dt;
  kernels::Dofmap map_w2h, map_depk;
  int pid_idx;
};

// Ports of ffsl_flux_xy_special_edge_1d (special = true) and ffsl_flux_xy_1d
// (special = false) for order 1. With special edges the reconstruction uses
// five cells (high_order_edges) and nirvana_special_edge near panel edges.
template <class EdgeDist>
KOKKOS_INLINE_FUNCTION void ffsl_flux_xy_1d(const Flux1dArgs& a, const bool special, const EdgeDist& ped_l,
                                            const EdgeDist& ped_r, const EdgeDist& ped_sw_l,
                                            const EdgeDist& ped_sw_r) {
  constexpr int maxl = 512, maxs = 33;
  const int order = 1;
  const int order_offset = special ? 1 : 0;
  const int recon_size = special ? 3 + 2 * order : 1 + 2 * order;
  const int nlayers = a.nlayers;
  const r_def inv_dt = 1.0 / a.dt;
  const int local_dofs[2] = {a.x_direction ? face_W : face_S, a.x_direction ? face_E : face_N};
  const r_def direction = a.x_direction ? 1.0 : -1.0;
  const int ndep_half = (a.ndep - 1) / 2;
  const int rel_idx_min = Kokkos::max(-a.extent_l, -ndep_half), rel_idx_max = Kokkos::min(a.extent_r, ndep_half);
  const auto smap = [&](const int rel) { return a.stencil_map[rel + a.max_extent]; };
  int rot_edge_dist_l = -FAR_AWAY, rot_edge_dist_r = FAR_AWAY;
  int edge_dist_local[maxs];
  if (special) {
    const int rotated_l = rotated_panel_neighbour(a.ipanel, local_dofs[0]);
    const int rotated_r = rotated_panel_neighbour(a.ipanel, local_dofs[1]);
    if (Kokkos::abs(rotated_l) > 0) rot_edge_dist_l = -Kokkos::abs(ped_l(a.pid_idx));
    if (Kokkos::abs(rotated_r) > 0) rot_edge_dist_r = Kokkos::abs(ped_r(a.pid_idx));
    const auto nearest = [&](const int pid, const int rotated, const bool beyond) {
      int l, r;
      if (rotated == 1 && beyond) {
        l = -Kokkos::abs(ped_sw_l(pid));
        r = Kokkos::abs(ped_sw_r(pid));
      } else if (rotated == -1 && beyond) {
        l = -Kokkos::abs(ped_sw_r(pid));
        r = Kokkos::abs(ped_sw_l(pid));
      } else {
        l = -Kokkos::abs(ped_l(pid));
        r = Kokkos::abs(ped_r(pid));
      }
      return Kokkos::abs(l) < Kokkos::abs(r) ? l : r;
    };
    for (int rel = -a.extent_l; rel <= -1; ++rel)
      edge_dist_local[rel + a.max_extent] =
          nearest(a.stencil_map_pid[rel + a.max_extent], rotated_l, rel < rot_edge_dist_l + 1);
    edge_dist_local[a.max_extent] = nearest(a.pid_idx, 0, false);
    for (int rel = 1; rel <= a.extent_r; ++rel)
      edge_dist_local[rel + a.max_extent] =
          nearest(a.stencil_map_pid[rel + a.max_extent], rotated_r, rel > rot_edge_dist_r - 1);
    for (int rel = -a.extent_l; rel <= a.extent_r; ++rel)
      if (Kokkos::abs(edge_dist_local[rel + a.max_extent]) > order) edge_dist_local[rel + a.max_extent] = 0;
  }
  r_def displacement[maxl], frac_dist[maxl], flux_k[maxl];
  int sign_disp[maxl], rel_dep_cell_idx[maxl], mono_option[maxl], spt_case[maxl];
  r_def field_local[maxl][5];
  for (int df_idx = 1; df_idx <= Kokkos::abs(a.face_selector); ++df_idx) {
    const int df = local_dofs[df_idx - Kokkos::min(0, a.face_selector) - 1];
    const int w2h_idx = a.map_w2h(a.cell, df);
    const int idx_dep = a.map_depk(a.cell, df) * a.ndep + ndep_half;
    const int dof_offset = (df == face_W || df == face_S) ? 0 : 1;
    for (int k = 0; k < nlayers; ++k) {
      displacement[k] = direction * a.dep_dist(w2h_idx + k);
      frac_dist[k] = Kokkos::fabs(displacement[k] - static_cast<r_def>(static_cast<int>(displacement[k])));
      sign_disp[k] = static_cast<int>(Kokkos::copysign(1.0, displacement[k]));
      rel_dep_cell_idx[k] = dof_offset - static_cast<int>(displacement[k]) + (1 - sign_disp[k]) / 2 - 1;
      flux_k[k] = 0.0;
    }
    for (int rel = rel_idx_min; rel <= rel_idx_max; ++rel) {
      const int k_low = a.dep_lowest_k(idx_dep + rel), k_high = a.dep_highest_k(idx_dep + rel);
      const bool swapped = special && (rel < rot_edge_dist_l + 1 || rel > rot_edge_dist_r - 1);
      const kernels::ConstData& f = swapped ? a.field_swapped : a.field;
      const kernels::ConstData& m = swapped ? a.mass_swapped : a.mass;
      if (k_high > -1) {
        const int col_idx = smap(rel);
        for (int k = k_low; k <= k_high; ++k) {
          const int int_cell_idx = 1 + sign_disp[k] * (dof_offset - rel - 1 + (1 - sign_disp[k]) / 2);
          const int s1 = Kokkos::abs(static_cast<int>(displacement[k])) - int_cell_idx >= 0 ? 1 : -1;
          const int s2 = int_cell_idx - 1 >= 0 ? 1 : -1;
          const int int_cell_switch = (1 + s1 * s2) / 2;
          flux_k[k] = flux_k[k] + int_cell_switch * f(col_idx + k) * m(col_idx + k);
        }
      }
    }
    bool monotone_same = true;
    for (int k = 0; k < nlayers; ++k) {
      if (special) {
        const int bounded = Kokkos::min(a.extent_r, Kokkos::max(-a.extent_l, rel_dep_cell_idx[k]));
        const int edge_dist = edge_dist_local[bounded + a.max_extent];
        spt_case[k] = (1 + sign_disp[k]) / 2 * (edge_dist + order + 1) + (1 - sign_disp[k]) / 2 * (order + 1 - edge_dist);
        mono_option[k] = spt_case[k] != order + 1 ? a.edge_monotone : a.monotone;
      } else {
        mono_option[k] = a.monotone;
      }
      if (k > 0 && mono_option[k] != mono_option[k - 1]) monotone_same = false;
    }
    (void)monotone_same;  // the per-layer and the column-wide forms give the same values
    for (int j = 1; j <= recon_size; ++j)
      for (int k = 0; k < nlayers; ++k) {
        const int rel = Kokkos::min(a.extent_r, Kokkos::max(-a.extent_l, rel_dep_cell_idx[k] + j - order - order_offset - 1));
        const int loc = (1 + sign_disp[k]) / 2 * j + (1 - sign_disp[k]) / 2 * (recon_size - j + 1);
        const int col_idx = smap(rel);
        if (special) {
          const int sa = rel - rot_edge_dist_l - 1 >= 0 ? 1 : -1, sb = rot_edge_dist_r - rel - 1 >= 0 ? 1 : -1;
          const r_def swap_switch = static_cast<r_def>(1 - (1 + sa) * (1 + sb) / 4);
          field_local[k][loc - 1] = (1.0 - swap_switch) * a.field(col_idx + k) + swap_switch * a.field_swapped(col_idx + k);
        } else {
          field_local[k][loc - 1] = a.field(col_idx + k);
        }
      }
    const r_def sixth = 1.0 / 6.0;
    for (int k = 0; k < nlayers; ++k) {
      const r_def* fl = field_local[k];
      r_def el, er, fc;
      r_def f3[3];
      if (special) {
        // nirvana_special_edge
        const r_def s1 = spt_case[k] == 1 ? 1.0 : 0.0, s2 = spt_case[k] == 2 ? 1.0 : 0.0,
                    s3 = spt_case[k] == 3 ? 1.0 : 0.0;
        el = sixth * (-s3 * fl[0] + (2.0 * s2 + 5.0 * s3) * fl[1] + (11.0 * s1 + 5.0 * s2 + 2.0 * s3) * fl[2] +
                      (-7.0 * s1 - s2) * fl[3] + 2.0 * s1 * fl[4]);
        er = sixth * (2.0 * s3 * fl[0] + (-s2 - 7.0 * s3) * fl[1] + (2.0 * s1 + 5.0 * s2 + 11.0 * s3) * fl[2] +
                      (5.0 * s1 + 2.0 * s2) * fl[3] - s1 * fl[4]);
        // monotonic_edge and the reconstruction with order 2: centred on fl[2]
        f3[0] = fl[1];
        f3[1] = fl[2];
        f3[2] = fl[3];
        fc = fl[2];
      } else {
        // nirvana_horizontal_edge
        el = (-fl[2] + 5.0 * fl[1] + 2.0 * fl[0]) * sixth;
        er = (-fl[0] + 5.0 * fl[1] + 2.0 * fl[2]) * sixth;
        f3[0] = fl[0];
        f3[1] = fl[1];
        f3[2] = fl[2];
        fc = fl[1];
      }
      monotonic_edge_1(f3, mono_option[k], a.min_val, el, er);
      const r_def recon = subgrid_quadratic_recon(frac_dist[k], fc, el, er, mono_option[k]);
      a.flux(w2h_idx + k) = inv_dt * (recon * a.frac_dry_flux(w2h_idx + k) + direction * sign_disp[k] * flux_k[k]);
    }
  }
}

// Port of ffsl_flux_xy_special_edge_code (or, where no panel edge is near,
// ffsl_flux_xy_1d), for order 1 with high-order edges. The x direction uses
// field_x and mass_x; the y direction field_y and mass_y.
void ffsl_flux_xy_special_edge(Model& model, const Field& flux, const Field& field_x, const Field& mass_x,
                               const Field& field_y, const Field& mass_y, const Field& dep_dist,
                               const Field& frac_dry_flux, const DepK& dep_lowest_k, const DepK& dep_highest_k,
                               const int stencil_extent, const int dep_stencil_extent, const int monotone,
                               const int edge_monotone, const r_def min_val, const r_def dt) {
  const NamelistTransport& t = model.settings.transport;
  if (!t.panel_edge_high_order) throw std::runtime_error("gungho_model port: panel_edge_high_order = false is not ported");
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  builtins::setval_c(flux, 0.0);
  for (const Field* f : {&field_x, &field_y}) exchange_to(*f, stencil_extent);
  for (const Field* f : {&mass_x, &mass_y}) exchange_to(*f, dep_stencil_extent);
  const Stencil2D& st = field_x.fs().stencil_cross2d(stencil_extent);
  const Stencil2D& stp = c.w3_2d->stencil_cross2d(stencil_extent);
  const auto smap = st.dofmap, pmap = stp.dofmap;
  const auto ssize = st.size;
  const auto fl = flux.data();
  const kernels::ConstData fx = field_x.data(), fy = field_y.data(), mx = mass_x.data(), my = mass_y.data(),
                           dep = dep_dist.data(), frac = frac_dry_flux.data();
  const kernels::Dofmap map_w2h = flux.fs().dofmap(), map_depk = c.w2h_2d->dofmap(), map_2d = c.w3_2d->dofmap();
  const auto low = dep_lowest_k.data, high = dep_highest_k.data;
  const int ndep = dep_lowest_k.ndata, nlayers = flux.fs().nlayers();
  const auto sel_ew = c.face_selector_ew, sel_ns = c.face_selector_ns;
  const auto pW = c.panel_edge_dist[ped_W], pE = c.panel_edge_dist[ped_E], pS = c.panel_edge_dist[ped_S],
             pN = c.panel_edge_dist[ped_N];
  const auto pid = model.coordinates.panel_id.data();
  const kernels::Dofmap map_pid = model.coordinates.panel_id.fs().dofmap();
  if (stencil_extent > 16) throw std::runtime_error("ffsl_flux_xy_special_edge: stencil too wide");
  psy::for_each_cell(
      "ffsl_flux_xy_special_edge", flux.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        constexpr int maxs = 33;
        const int me = stencil_extent;
        int map_x[maxs], map_y[maxs], pid_x[maxs], pid_y[maxs];
        const int xl = ssize(cell, face_W) - 1, xr = ssize(cell, face_E) - 1;
        const int yl = ssize(cell, face_S) - 1, yr = ssize(cell, face_N) - 1;
        const int c2 = map_2d(cell, 0);
        for (int i = -xl; i <= 0; ++i) {
          map_x[i + me] = smap(cell, face_W, -i, 0);
          pid_x[i + me] = pmap(c2, face_W, -i, 0);
        }
        for (int i = 1; i <= xr; ++i) {
          map_x[i + me] = smap(cell, face_E, i, 0);
          pid_x[i + me] = pmap(c2, face_E, i, 0);
        }
        for (int i = -yl; i <= 0; ++i) {
          map_y[i + me] = smap(cell, face_S, -i, 0);
          pid_y[i + me] = pmap(c2, face_S, -i, 0);
        }
        for (int i = 1; i <= yr; ++i) {
          map_y[i + me] = smap(cell, face_N, i, 0);
          pid_y[i + me] = pmap(c2, face_N, i, 0);
        }
        const int pidx = map_pid(cell, 0);
        const int ipanel = static_cast<int>(pid(pidx));
        const int dW = pW(pidx), dE = pE(pidx), dS = pS(pidx), dN = pN(pidx);
        Flux1dArgs a{cell, nlayers, true, fl, fx, fy, mx, my, dep, frac, low, high, xl, xr, me, map_x, pid_x,
                     ipanel, sel_ew(c2), ndep, monotone, edge_monotone, min_val, dt, map_w2h, map_depk, pidx};
        const int order = 1;
        bool special = crosses_panel_edge(dW, dE, Kokkos::max(xl, xr), order, sel_ew(c2), face_W, face_E, high, ndep,
                                          map_depk(cell, face_W) * ndep, map_depk(cell, face_E) * ndep);
        ffsl_flux_xy_1d(a, special, pW, pE, pS, pN);
        Flux1dArgs b{cell, nlayers, false, fl, fy, fx, my, mx, dep, frac, low, high, yl, yr, me, map_y, pid_y,
                     ipanel, sel_ns(c2), ndep, monotone, edge_monotone, min_val, dt, map_w2h, map_depk, pidx};
        special = crosses_panel_edge(dS, dN, Kokkos::max(yl, yr), order, sel_ns(c2), face_S, face_N, high, ndep,
                                     map_depk(cell, face_S) * ndep, map_depk(cell, face_N) * ndep);
        ffsl_flux_xy_1d(b, special, pS, pN, pE, pW);
      });
  flux.set_dirty();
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
  ops::exchange_if_dirty(field);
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
    if (t.wind_mono_top && ft.name == "wind" && ft.vertical_monotone == 1)
      throw std::runtime_error("gungho_model port: wind_mono_top is not ported");
    ffsl_flux_z_nirvana(mass_flux, frac, dep_pts_z, field_n, get_third_dl_dz(model), dz, detj, step_dt,
                        ft.vertical_monotone, min_val, ft.log_space);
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
  const auto full = uvw.data();
  const kernels::ConstData h = uv.data(), v = w.data();
  const kernels::Dofmap map_w2 = uvw.fs().dofmap(), map_w2h = uv.fs().dofmap(), map_w2v = w.fs().dofmap(),
                        map_2d = c.w3_2d->dofmap();
  const auto sel_ew = c.face_selector_ew, sel_ns = c.face_selector_ns;
  const int nlayers = uvw.fs().nlayers();
  const Mesh& mesh = uvw.fs().mesh();
  psy::for_each_cell_coloured(
      "combine_w2_field", mesh, mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int sel[2] = {sel_ew(map_2d(cell, 0)), sel_ns(map_2d(cell, 0))};
        const int first[2] = {face_W, face_S}, second[2] = {face_E, face_N};
        for (int d = 0; d < 2; ++d)
          for (int i = 1; i <= Kokkos::abs(sel[d]); ++i) {
            const int df = (i - Kokkos::min(0, sel[d])) == 1 ? first[d] : second[d];
            for (int k = 0; k < nlayers; ++k) full(map_w2(cell, df) + k) = h(map_w2h(cell, df) + k);
          }
        for (int k = 0; k <= nlayers; ++k) full(map_w2(cell, 4) + k) = v(map_w2v(cell, 0) + k);
      });
  uvw.set_dirty();
}

// Port of end_of_conservative_step_alg (no minimum value, no limited area).
void end_of_conservative_step(FieldTransport& ft, const Field& field_np1, const Field& flux) {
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
  if (ft.name == "density") ft.tc.get_flux_precomputations().initialise_step(ft.split_step, flux);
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
const Field& rmultiplicity_w2h_impl(Model& model, const int m) {
  const auto fs = mesh_fs(model, m, FsKind::W2H);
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

// Port of w3_to_w2_average_kernel for a W2H field: each face the
// multiplicity-weighted sum of its cells' values.
void w3_to_w2_average_impl(const Field& w2, const Field& w3, const Field& rmult) {
  // The loop includes the first halo cells, so they need up-to-date values.
  ops::exchange_if_dirty(w3);
  ops::exchange_if_dirty(rmult);
  const auto out = w2.data();
  const kernels::ConstData in = w3.data(), rm = rmult.data();
  const kernels::Dofmap map_w2 = w2.fs().dofmap(), map_w3 = w3.fs().dofmap();
  const int nlayers = w3.fs().nlayers();
  if (w2.fs().ndf() != 4) throw std::runtime_error("w3_to_w2_average: only W2H is ported");
  const Mesh& mesh = w2.fs().mesh();
  psy::for_each_cell_coloured(
      "w3_to_w2_average", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int df = 0; df < 4; ++df)
          for (int k = 0; k < nlayers; ++k) {
            const int i = map_w2(cell, df) + k;
            out(i) = out(i) + in(map_w3(cell, 0) + k) * rm(map_w2(cell, df));
          }
      });
  w2.set_dirty();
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
  const auto out = correction.data();
  const kernels::ConstData dry = dry_flux_prime.data(), tf = theta_factor.data();
  const kernels::Dofmap map_sh = correction.fs().dofmap(), map_p = dry_flux_prime.fs().dofmap(),
                        map_2d = c.w3_2d->dofmap();
  const auto sel_ew = c.face_selector_ew, sel_ns = c.face_selector_ns;
  const int nl_sh = correction.fs().nlayers();
  psy::for_each_cell(
      "consistent_dispersion", correction.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ew = sel_ew(map_2d(cell, 0)), ns = sel_ns(map_2d(cell, 0));
        for (int j = 1; j <= Kokkos::abs(ew) + Kokkos::abs(ns); ++j) {
          const int face = face_from_face_selector(j, ew, ns);
          const int a = map_sh(cell, face), b = map_p(cell, face);
          out(a) = 0.0;
          for (int k = 1; k <= nl_sh - 2; ++k) out(a + k) = tf(a + k) * (dry(b + k) - dry(b + k - 1));
          out(a + nl_sh - 1) = 0.0;
        }
      });
  correction.set_dirty();
}

// Port of end_of_consistent_step_alg for a Wtheta field transported on the
// shifted mesh (no minimum value, no limited area), with the theta
// dispersion correction.
void end_of_consistent_step(FieldTransport& ft, const Field& field_np1, const Field& flux) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  FluxPrecomputations& fp = ft.tc.get_flux_precomputations();
  if (field_np1.fs().kind() != FsKind::Wtheta)
    throw std::runtime_error("gungho_model port: consistent FFSL is ported for Wtheta fields only");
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

// Port of ffsl_control for one split step.

// ---------------------------------------------------------------------------
// Vertical semi-Lagrangian transport in advective form
// (vertical_sl_advective_alg: compute_vertical_{linear,cubic}_coef and
// vertical_cubic_sl kernels, sl_support_mod), on W3 and Wtheta columns.
// ---------------------------------------------------------------------------


// gfortran's SIGN(a, b): |a| with the sign bit of b.
inline r_def fsign(const r_def a, const r_def b) { return std::copysign(std::fabs(a), b); }

// The departure level of every Wtheta level of a column, and the W3 version,
// as compute_vertical_*_coef_code (1-based arrays; index 0 unused).
struct SlColumn {
  std::vector<int> k_dep;
  std::vector<r_def> z_dep, z_arr, dz;
  int n = 0;  // number of points: nlayers + 1 (Wtheta) or nlayers (W3)
};

SlColumn sl_departure_column(const r_def* displacement, const r_def* height, const int nlayers, const bool wtheta) {
  std::vector<int> int_disp(nlayers + 2), k_dep(nlayers + 2);
  std::vector<r_def> frac_dist(nlayers + 2), sign_offset(nlayers + 2), z_arr(nlayers + 2), z_dep(nlayers + 2);
  for (int k = 1; k <= nlayers + 1; ++k) {
    const r_def d = displacement[k - 1];
    z_arr[k] = height[k - 1];
    int_disp[k] = static_cast<int>(d);  // INT: towards zero
    frac_dist[k] = std::fabs(d - static_cast<r_def>(int_disp[k]));
    sign_offset[k] = 0.5 * (1.0 + fsign(1.0, d));
  }
  k_dep[1] = 1;
  z_dep[1] = z_arr[1];
  for (int k = 2; k <= nlayers; ++k) {
    k_dep[k] = std::max(k - int_disp[k] - static_cast<int>(sign_offset[k]), 1);
    z_dep[k] = z_arr[k_dep[k]] * (frac_dist[k] * sign_offset[k] + (1.0 - frac_dist[k]) * (1.0 - sign_offset[k])) +
               z_arr[k_dep[k] + 1] * ((1.0 - frac_dist[k]) * sign_offset[k] + frac_dist[k] * (1.0 - sign_offset[k]));
  }
  k_dep[nlayers + 1] = nlayers;
  z_dep[nlayers + 1] = z_arr[nlayers + 1];
  SlColumn c;
  if (wtheta) {
    c.n = nlayers + 1;
    c.k_dep = k_dep;
    c.z_dep = z_dep;
    c.z_arr = z_arr;
    c.dz.assign(nlayers + 2, 0.0);
    for (int k = 1; k <= nlayers; ++k) c.dz[k] = z_arr[k + 1] - z_arr[k];
    c.dz[nlayers + 1] = c.dz[nlayers];
    return c;
  }
  c.n = nlayers;
  c.z_dep.assign(nlayers + 1, 0.0);
  c.z_arr.assign(nlayers + 1, 0.0);
  c.dz.assign(nlayers + 1, 0.0);
  c.k_dep.assign(nlayers + 1, 0);
  for (int k = 1; k <= nlayers; ++k) {
    c.z_dep[k] = 0.5 * (z_dep[k] + z_dep[k + 1]);
    c.z_arr[k] = 0.5 * (z_arr[k] + z_arr[k + 1]);
  }
  for (int k = 1; k <= nlayers - 1; ++k) c.dz[k] = c.z_arr[k + 1] - c.z_arr[k];
  c.dz[nlayers] = c.dz[nlayers - 1];
  for (int k = 1; k <= nlayers; ++k) {
    // min(z_arr_w3(nlayers), max(z_arr_w3(1), z_dep_w3)), as gfortran's MIN and MAX
    r_def v = c.z_dep[k];
    if (c.z_arr[1] > v) v = c.z_arr[1];
    if (v > c.z_arr[nlayers]) v = c.z_arr[nlayers];
    c.z_dep[k] = v;
  }
  c.k_dep[1] = 1;
  for (int k = 2; k <= nlayers - 1; ++k) {
    const int j_max = std::min(std::max(k_dep[k], k_dep[k + 1]), nlayers);
    const int j_min = std::min(k_dep[k], k_dep[k + 1]);
    int j_dep = j_min;
    for (int j = j_max; j >= j_min; --j)
      if (c.z_dep[k] > c.z_arr[j]) {
        j_dep = j;
        break;
      }
    c.k_dep[k] = j_dep;
  }
  c.k_dep[nlayers] = nlayers - 1;
  return c;
}

const FfslTransport::SlWeights& sl_weights(FfslTransport& tc, const Field& field, const bool hermite, const int splitting,
                                           const int step) {
  Model& model = tc.model;
  const FunctionSpace& fs = field.fs();
  const bool wtheta = fs.kind() == FsKind::Wtheta;
  const int frac = get_splitting_fraction(splitting, step);
  const int s = wtheta ? 1 : 0, o = hermite ? 1 : 0;
  FfslTransport::SlWeights& w = tc.sl_weights[s][o][frac];
  if (tc.sl_weights_built[s][o][frac]) return w;
  if (!model.settings.departure_vertical_method.empty() && model.settings.departure_vertical_method != "timeaverage")
    throw std::runtime_error("gungho_model port: only the 'timeaverage' vertical departure method is ported");
  // get_dep_dist_z: the vertical step of the split FFSL precomputations.
  FluxPrecomputations& fp = tc.get_split_ffsl_precomputations(splitting, step);
  const Field& dep = fp.dep_dist(2, false, 0);
  const Field& height = model.height_wth;
  const auto dep_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dep.data());
  const auto z_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), height.data());
  const int nlayers = fs.nlayers();
  const int npts = wtheta ? nlayers + 1 : nlayers;
  for (int i = 0; i < 4; ++i) {
    w.coef[i].assign(fs.undf(), 0.0);
    w.index[i].assign(fs.undf(), 0);
  }
  const FunctionSpace& w2v = dep.fs();
  const FunctionSpace& wt = height.fs();
  for (int cell = 0; cell < fs.mesh().last_edge_cell(); ++cell) {
    const SlColumn c = sl_departure_column(&dep_h(w2v.dofmap_host(cell, 0)), &z_h(wt.dofmap_host(cell, 0)), nlayers, wtheta);
    const int base = fs.dofmap_host(cell, 0);
    for (int k = 1; k <= npts; ++k) {
      const int km = c.k_dep[k];
      const r_def xi = (c.z_dep[k] - c.z_arr[km]) / c.dz[km];
      if (!hermite) {  // compute_linear_coeffs
        w.coef[1][base + k - 1] = xi;
        w.coef[0][base + k - 1] = 1.0 - xi;
        continue;
      }
      // compute_cubic_hermite_coeffs
      const int i1 = std::max(1, km - 1), i2 = km, i3 = std::min(npts, km + 1), i4 = std::min(npts, km + 2);
      const r_def alpha = c.dz[i1] / c.dz[i2];
      const r_def beta = c.dz[i3] / c.dz[i2];
      const r_def inv_1p_alpha = 1.0 / (1.0 + alpha);
      const r_def inv_1p_beta = 1.0 / (1.0 + beta);
      const r_def xip2 = xi * xi;
      const r_def xip3 = xi * (xi * xi);
      const r_def c1 = 2.0 * xip3 - 3.0 * xip2 + 1.0;
      const r_def c2 = 1.0 - c1;
      const r_def c3 = xip3 - 2.0 * xip2 + xi;
      const r_def c4 = xip3 - xip2;
      r_def a, b, cc, d;
      if (i1 == i2) {
        a = 0.0;
        b = c1 - c3 - c4 * inv_1p_beta;
        cc = c2 + c3;
        d = c4 * inv_1p_beta;
      } else if (i3 == i4) {
        a = -c3 * inv_1p_alpha;
        b = c1 - c4;
        cc = c2 + c4 + c3 * inv_1p_alpha;
        d = 0.0;
      } else {
        a = -c3 * inv_1p_alpha;
        b = c1 - c4 * inv_1p_beta;
        cc = c2 + c3 * inv_1p_alpha;
        d = c4 * inv_1p_beta;
      }
      const int dof = base + k - 1;
      w.coef[0][dof] = a;
      w.coef[1][dof] = b;
      w.coef[2][dof] = cc;
      w.coef[3][dof] = d;
      w.index[0][dof] = i1;
      w.index[1][dof] = i2;
      w.index[2][dof] = i3;
      w.index[3][dof] = i4;
    }
  }
  tc.sl_weights_built[s][o][frac] = true;
  return w;
}

// vertical_sl_advective_alg with cubic Hermite interpolation (reversible).
void vertical_sl_advective(FieldTransport& ft, const Field& field_np1, const Field& field_n) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  if (t.vertical_sl_order != "cubic")
    throw std::runtime_error("gungho_model port: only cubic vertical semi-Lagrangian transport is ported");
  if (!ft.reversible)
    throw std::runtime_error("gungho_model port: only reversible (cubic Hermite) vertical semi-Lagrangian is ported");
  const int monotone = ft.vertical_monotone, monotone_order = t.vertical_monotone_order[ft.index];
  if (monotone != 1 && monotone != 4 && monotone != 5) throw std::runtime_error("vertical_sl_advective: Invalid monotone");
  const FunctionSpace& fs = field_n.fs();
  if (fs.kind() != FsKind::W3 && fs.kind() != FsKind::Wtheta)
    throw std::runtime_error("gungho_model port: vertical semi-Lagrangian transport of this space is not ported");
  builtins::setval_X(field_np1, field_n);
  const FfslTransport::SlWeights& lin = sl_weights(ft.tc, field_n, false, ft.splitting, ft.split_step);
  const FfslTransport::SlWeights& cub = sl_weights(ft.tc, field_n, true, ft.splitting, ft.split_step);
  const int nlayers = fs.nlayers();
  const int nl = fs.kind() == FsKind::Wtheta ? nlayers : nlayers - 1;
  auto f = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), field_np1.data());
  const r_def eps_r_tran = 2.220446049250313e-16;
  std::vector<r_def> dep(nl + 1);
  std::array<std::vector<r_def>, 4> loc;
  for (auto& v : loc) v.assign(nl + 1, 0.0);
  for (int cell = 0; cell < fs.mesh().last_edge_cell(); ++cell) {
    const int wf = fs.dofmap_host(cell, 0);
    for (int k = 1; k <= nl; ++k)
      for (int i = 0; i < 4; ++i) loc[i][k] = f(wf + cub.index[i][wf + k - 1] - 1);
    for (int k = 1; k <= nl; ++k) {
      const int c = wf + k - 1;
      if (ft.log_space) {
        r_def l[4];
        for (int i = 0; i < 4; ++i) l[i] = std::log(std::max(std::fabs(loc[i][k]), eps_r_tran));
        dep[k] = std::exp(cub.coef[0][c] * l[0] + cub.coef[1][c] * l[1] + cub.coef[2][c] * l[2] + cub.coef[3][c] * l[3]);
      } else {
        dep[k] = cub.coef[0][c] * loc[0][k] + cub.coef[1][c] * loc[1][k] + cub.coef[2][c] * loc[2][k] +
                 cub.coef[3][c] * loc[3][k];
      }
    }
    if (monotone != 1) {
      // monotone_cubic_sl
      for (int k = 1; k <= nl; ++k) {
        const int c = wf + k - 1;
        const r_def f1 = loc[0][k], f2 = loc[1][k], f3 = loc[2][k], f4 = loc[3][k], fd = dep[k];
        r_def tau;
        if (monotone == 4) {
          tau = 0.5 + fsign(0.5, (f2 - fd) * (f3 - fd));
        } else {
          tau = (0.5 + fsign(0.5, (f2 - fd) * (f3 - fd))) *
                (1.0 - (0.5 + fsign(0.5, (f2 - f1) * (f3 - f4))) * (0.5 + fsign(0.5, (fd - f2) * (f2 - f1))));
        }
        const r_def l1 = lin.coef[0][c], l2 = lin.coef[1][c];
        if (monotone_order == 1) {
          // MIN(MAX(f2, f3), MAX(fd, MIN(f2, f3)))
          const r_def mx23 = f3 > f2 ? f3 : f2, mn23 = f3 < f2 ? f3 : f2;
          const r_def inner = mn23 > fd ? mn23 : fd;
          const r_def m = inner < mx23 ? inner : mx23;
          dep[k] = (1.0 - tau) * fd + tau * m;
        } else if (monotone_order == 2) {
          dep[k] = (1.0 - tau) * fd + tau * (l1 * f2 + l2 * f3);
        } else {
          const r_def sigma = 0.5 + fsign(0.5, (fd - f2) * (f3 - f2));
          dep[k] = (1.0 - tau) * fd + tau * ((1.0 - sigma) * (f2 + (f3 - f2) * (l2 * (l2 * l2))) +
                                             sigma * (f3 - (f3 - f2) * (l1 * (l1 * l1))));
        }
      }
    }
    for (int k = 1; k <= nl; ++k) f(wf + k - 1) = dep[k];
  }
  Kokkos::deep_copy(field_np1.data(), f);
  field_np1.set_dirty();
  // end_of_advective_step_alg
  if (ft.split_step == get_num_split_steps(ft.splitting) && ft.enforce_min_value)
    builtins::inc_max_aX(ft.min_value, field_np1);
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
  if (fs.kind() != FsKind::W3 && fs.kind() != FsKind::Wtheta)
    throw std::runtime_error("gungho_model port: horizontal semi-Lagrangian transport of this space is not ported");
  if (!model.u.fs().mesh().is_spherical())
    throw std::runtime_error("gungho_model port: horizontal semi-Lagrangian transport is ported for the cubed sphere only");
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
  horizontal_linear_sl(field_xp, field_yp, field_big_halo, dep_extent, *dep_dist);
  const r_def one_over_dt = 1.0 / dt, half_dt = 0.5 * dt;
  builtins::X_minus_Y(half_increment_x, field_n, field_xp);
  builtins::inc_a_times_X(one_over_dt, half_increment_x);
  builtins::X_minus_bY(field_x, field_n, half_dt, half_increment_x);
  builtins::X_minus_Y(half_increment_y, field_n, field_yp);
  builtins::inc_a_times_X(one_over_dt, half_increment_y);
  builtins::X_minus_bY(field_y, field_n, half_dt, half_increment_y);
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
  horizontal_cubic_sl_sphere(model, increment_x, increment_y, field_x_big_halo, field_y_big_halo, stencil_extent,
                             *dep_dist, ft.horizontal_monotone);
  builtins::X_plus_Y(increment, increment_x, increment_y);
  builtins::X_plus_Y(field_np1, field_n, increment);
  // end_of_advective_step_alg
  if (ft.split_step == get_num_split_steps(ft.splitting) && ft.enforce_min_value)
    builtins::inc_max_aX(ft.min_value, field_np1);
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
        end_of_conservative_step(ft, field_np1, direction == Direction::h ? flux_h : flux_v);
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
      end_of_conservative_step(ft, field_np1, mass_flux);
      break;
    case 3:
      builtins::inc_a_times_X(step_dt, mass_flux);
      end_of_consistent_step(ft, field_np1, mass_flux);
      break;
    case 2:
      // end_of_advective_step_alg
      if (ft.split_step == get_num_split_steps(ft.splitting) && ft.enforce_min_value)
        builtins::inc_max_aX(ft.min_value, field_np1);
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
  if ((ft.horizontal_method != 1 && ft.horizontal_method != 2) ||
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
  const r_def dt = tc.dt_substep * tc.num_substeps;
  // The Fortran's module constants for the water species.
  constexpr r_def Rv = gas_constant_h2o, cpv = 1850.0, cl = 4180.0, ci = 2100.0;
  // div_u is on the shifted W3, with Wtheta's dof numbering.
  psy::invoke(ffsl_k::theta_moist_source_kernel{Rv, cpv, cl, ci}, theta, div_u.viewed_on(theta.fs_ptr()),
              mr[imr_v], mr[imr_cl], mr[imr_r], mr[imr_ci], mr[imr_s], mr[imr_g], dt, s.cp, s.rd);
}


// Port of solver_moist_correction_alg (solver_moisture_conservation): the
// transported mixing ratios corrected so that, with the solver's dry mass
// flux, each is conserved: an upwind flux of rho*m on the shifted mesh,
// limited so no cell loses more than it holds, then m = (rho*m - div)/rho_np1,
// clipped at zero. Host loops in the Fortran's cell order.
void solver_moist_correction(Model& model, const std::array<Field, 6>& mr, const Field& rho_np1, const Field& rho_star,
                             const Field& dry_flux) {
  const auto sh_w3 = mesh_fs(model, 1, FsKind::W3), sh_w2 = mesh_fs(model, 1, FsKind::W2);
  const Field& volume = mesh_detj(model, 1);
  const Field& detj_prime = get_detj_at_w3(model);
  // obtain_shifted_rho (apply_w3_to_sh_w3_code)
  const auto shifted_rho = [&](const Field& prime) {
    const Field out(sh_w3, "rho_shifted");
    const auto o = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), out.data());
    const auto f = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), prime.data());
    const auto dp = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), detj_prime.data());
    const auto ds = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), volume.data());
    const int nl = sh_w3->nlayers();
    for (int cell = 0; cell < sh_w3->mesh().last_edge_cell(); ++cell) {
      const int a = sh_w3->dofmap_host(cell, 0), b = prime.fs().dofmap_host(cell, 0);
      o(a) = 0.5 * f(b) * dp(b) / ds(a);
      for (int k = 1; k <= nl - 2; ++k) o(a + k) = (0.5 * dp(b + k) * f(b + k) + 0.5 * dp(b + k - 1) * f(b + k - 1)) / ds(a + k);
      o(a + nl - 1) = 0.5 * f(b + nl - 2) * dp(b + nl - 2) / ds(a + nl - 1);
    }
    Kokkos::deep_copy(out.data(), o);
    out.set_dirty();
    return out;
  };
  const Field rho_star_sh = shifted_rho(rho_star), rho_np1_sh = shifted_rho(rho_np1);
  const Field dry_sh(sh_w2, "dry_flux_shifted");
  builtins::setval_c(dry_sh, 0.0);
  consist_w2_to_sh(model, dry_sh, dry_flux);
  for (const Field* f : {&dry_sh, &volume}) exchange_to(*f, 1);
  const FunctionSpace &w2 = *sh_w2, &w3 = *sh_w3;
  const int nl = w3.nlayers(), ncells = w3.mesh().last_halo_cell(1);
  constexpr r_def sign_face[6] = {-1.0, 1.0, 1.0, -1.0, -1.0, 1.0};
  constexpr r_def EPS = 2.220446049250313e-16;
  const auto dfl = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dry_sh.data());
  const auto vol = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), volume.data());
  constexpr int nummr_to_transport = 4;
  for (int i = 0; i < nummr_to_transport; ++i) {
    const Field rho_x_star(sh_w3, "rho_X_star");
    // mr is on Wtheta; the Fortran passes it beside shifted-mesh W3 fields (same dof numbering)
    builtins::X_times_Y(rho_x_star, rho_star_sh, mr[i].viewed_on(sh_w3));
    exchange_to(rho_x_star, 1);
    exchange_to(mr[i], 1);
    const auto rx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rho_x_star.data());
    const auto m = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), mr[i].data());
    std::vector<r_def> tflux(w2.undf(), 0.0);
    // upwind_tracer_flux_code
    for (int cell = 0; cell < ncells; ++cell) {
      const int b3 = w3.dofmap_host(cell, 0);
      for (int df = 0; df < 6; ++df) {
        const int b2 = w2.dofmap_host(cell, df);
        for (int k = 0; k < nl; ++k) {
          const r_def sw = 0.5 * (1.0 + std::copysign(1.0, sign_face[df] * dfl(b2 + k)));
          tflux[b2 + k] = tflux[b2 + k] + sw * m(b3 + k) * dfl(b2 + k);
        }
      }
    }
    // flux_limiter_code
    for (int cell = 0; cell < ncells; ++cell) {
      const int b3 = w3.dofmap_host(cell, 0);
      std::vector<r_def> out(nl, 0.0);
      for (int df = 0; df < 6; ++df) {
        const int b2 = w2.dofmap_host(cell, df);
        for (int k = 0; k < nl; ++k) out[k] = out[k] + std::max(0.0, sign_face[df] * tflux[b2 + k]);
      }
      for (int df = 0; df < 6; ++df) {
        const int b2 = w2.dofmap_host(cell, df);
        for (int k = 0; k < nl; ++k) {
          const r_def a_scaling = std::min(1.0, rx(b3 + k) * vol(b3 + k) / std::max(out[k], EPS));
          const r_def sw = 0.5 * (1.0 - std::copysign(1.0, sign_face[df] * tflux[b2 + k]));
          tflux[b2 + k] = tflux[b2 + k] * (1.0 - sw + a_scaling * sw);
        }
      }
    }
    const Field tracer_flux(sh_w2, "tracer_flux");
    {
      auto h = Kokkos::create_mirror_view(tracer_flux.data());
      for (int j = 0; j < w2.undf(); ++j) h(j) = tflux[j];
      Kokkos::deep_copy(tracer_flux.data(), h);
    }
    const Field inc(sh_w3, "rho_X_inc"), rho_x_np1(sh_w3, "rho_X_np1");
    fv_divergence_3d_ffsl(inc, tracer_flux, volume);
    builtins::X_minus_Y(rho_x_np1, rho_x_star, inc);
    builtins::X_divideby_Y(mr[i].viewed_on(sh_w3), rho_x_np1, rho_np1_sh);
    builtins::inc_max_aX(0.0, mr[i]);
  }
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
  ops::exchange_if_dirty(theta);
  ops::exchange_if_dirty(u);
  ops::exchange_if_dirty(dx_at_w2);
  const FunctionSpace &wt = theta.fs(), &w2 = u.fs();
  const StencilDofmap& st_u = w2.stencil_cross(1);
  const int nlayers = wt.nlayers();
  const kernels::ConstData un = u.data(), dx = dx_at_w2.data();
  const auto ui = du.data();
  const auto map_u = st_u.dofmap;
  const auto size_u = st_u.local_size;
  const kernels::Dofmap cmap_u = w2.dofmap(), map_2d = c.w3_2d->dofmap();
  const auto sel_ew = c.face_selector_ew, sel_ns = c.face_selector_ns;
  constexpr int max_l = 512;
  if (nlayers > max_l) throw std::runtime_error("apply_viscosity: too many layers");
  // tracer_viscosity_code (ffsl_k::tracer_viscosity_kernel)
  psy::invoke(ffsl_k::tracer_viscosity_kernel{}, dtheta, psy::stencil(theta, 1), dx_at_w2, mu);
  // momentum_viscosity_code (owned cells; each shared face from the cell its
  // face selectors give it to)
  psy::for_each_cell(
      "momentum_viscosity", w2.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        if (size_u(cell) < 5) return;
        const auto un_ = [&](const int f, const int s, const int k) { return un(map_u(cell, s, f) + k); };
        const auto dxs = [&](const int f, const int s, const int k) { return dx(map_u(cell, s, f) + k); };
        const int ew = sel_ew(map_2d(cell, 0)), ns = sel_ns(map_2d(cell, 0));
        for (int j = 1; j <= Kokkos::abs(ew) + Kokkos::abs(ns); ++j) {
          const int df = face_from_face_selector(j, ew, ns);  // 0..3
          const int nb = df + 1;                              // the stencil cell across face df
          const auto inv = [&](const int k, r_def& ix2, r_def& iy2, r_def& iz2) {
            const r_def az = 2.0 / (dxs(4, 0, k) + dxs(4, nb, k));
            iz2 = az * az;
            if (df == 0 || df == 2) {
              const r_def a = dxs(df, 0, k);
              ix2 = 1.0 / (a * a);
              const r_def ay = 4.0 / (dxs(1, 0, k) + dxs(3, 0, k) + dxs(1, nb, k) + dxs(3, nb, k));
              iy2 = ay * ay;
            } else {
              const r_def ax = 4.0 / (dxs(0, 0, k) + dxs(2, 0, k) + dxs(0, nb, k) + dxs(2, nb, k));
              ix2 = ax * ax;
              const r_def a = dxs(df, 0, k);
              iy2 = 1.0 / (a * a);
            }
          };
          const auto value = [&](const int k, const int km, const int kp) {
            r_def ix2, iy2, iz2;
            inv(k, ix2, iy2, iz2);
            const r_def d2dx = (un_(df, 1, k) - 2.0 * un_(df, 0, k) + un_(df, 3, k)) * ix2;
            const r_def d2dy = (un_(df, 2, k) - 2.0 * un_(df, 0, k) + un_(df, 4, k)) * iy2;
            const r_def d2dz = (un_(df, 0, kp) - 2.0 * un_(df, 0, k) + un_(df, 0, km)) * iz2;
            return mu * (d2dx + d2dy + d2dz);
          };
          const int o = cmap_u(cell, df);
          ui(o) = value(0, 0, 1);
          for (int k = 1; k <= nlayers - 2; ++k) ui(o + k) = value(k, k - 1, k + 1);
          ui(o + nlayers - 1) = value(nlayers - 1, nlayers - 2, nlayers - 1);
        }
        // the vertical wind at interior levels (bottom faces of layers 1..)
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def ax = 2.0 / (dxs(0, 0, k) + dxs(2, 0, k)), ay = 2.0 / (dxs(1, 0, k) + dxs(3, 0, k));
          const r_def az = dxs(4, 0, k);
          const r_def idx2 = ax * ax, idy2 = ay * ay, idz2 = 1.0 / (az * az);
          const r_def d2dx = (un_(4, 1, k) - 2.0 * un_(4, 0, k) + un_(4, 3, k)) * idx2;
          const r_def d2dy = (un_(4, 2, k) - 2.0 * un_(4, 0, k) + un_(4, 4, k)) * idy2;
          const r_def d2dz = (un_(5, 0, k) - 2.0 * un_(4, 0, k) + un_(4, 0, k - 1)) * idz2;
          ui(cmap_u(cell, 4) + k) = mu * (d2dx + d2dy + d2dz);
        }
      });
  du.set_dirty();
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
  ops::exchange_if_dirty(z);
  const Field inc(z.fs_ptr(), "chi3_inc");
  builtins::setval_c(inc, 0.0);
  if (mol_theta) {
    // hori_wt_update_alg: the method-of-lines horizontal advection of height,
    // on r_tran copies of the wind and height (real_to_real_x over the
    // annexed dofs); the copies, not wind_h, are exchanged.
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
