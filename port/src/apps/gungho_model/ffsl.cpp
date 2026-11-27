// See ffsl.hpp.
#include "apps/gungho_model/ffsl.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/log.hpp"
#include "infrastructure/psy.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

struct FfslState {
  FfslMeshConstants mesh_constants;
  bool mesh_constants_built = false;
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
    for (int d = 0; d < 4; ++d) c.panel_edge_dist[d] = to_view(dist[d], "panel_edge_dist");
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
  }
  throw std::runtime_error("gungho_model port: transport splitting " + std::to_string(splitting) + " is not ported");
}

Direction get_splitting_direction(const int splitting, const int step) {
  if (splitting == splitting_none) return Direction::d3;
  if (splitting == splitting_strang_vhv) return step == 2 ? Direction::h : Direction::v;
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
  const auto d = difference.data();
  const kernels::ConstData f = flux.data();
  const kernels::Dofmap map_w3 = difference.fs().dofmap(), map_f = flux.fs().dofmap();
  const int nlayers = difference.fs().nlayers();
  psy::for_each_cell(
      "fv_difference", difference.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int w3 = map_w3(cell, 0);
        for (int k = 0; k < nlayers; ++k) {
          switch (which) {
            case Difference::z: d(w3 + k) = f(map_f(cell, 0) + k + 1) - f(map_f(cell, 0) + k); break;
            case Difference::d2:
              d(w3 + k) = f(map_f(cell, face_E) + k) - f(map_f(cell, face_W) + k) + f(map_f(cell, face_S) + k) -
                          f(map_f(cell, face_N) + k);
              break;
            case Difference::x: d(w3 + k) = f(map_f(cell, face_E) + k) - f(map_f(cell, face_W) + k); break;
            case Difference::y: d(w3 + k) = f(map_f(cell, face_S) + k) - f(map_f(cell, face_N) + k); break;
          }
        }
      });
  difference.set_dirty();
}

// Port of vert_dep_dist_ffsl_code: in each column, how many cells (and what
// fraction of the next) the flux through each level empties, and the part of
// the flux in that fraction.
void vert_dep_dist_ffsl(const Field& dep_dist, const Field& frac_flux, const Field& flux, const Field& mass) {
  const auto dep = dep_dist.data(), frac = frac_flux.data();
  const kernels::ConstData w = flux.data(), detj = mass.data();
  const kernels::Dofmap map_w2v = flux.fs().dofmap(), map_w3 = mass.fs().dofmap();
  const int nlayers = flux.fs().nlayers();
  psy::for_each_cell(
      "vert_dep_dist_ffsl", flux.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int base = map_w2v(cell, 0), w3 = map_w3(cell, 0);
        frac(base) = 0.0;
        dep(base) = 0.0;
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def flux_face_k = w(base + k);
          int max_num_cells, offset, sign_flux;
          if (flux_face_k >= 0.0) {
            max_num_cells = k;
            offset = 0;
            sign_flux = 1;
          } else {
            max_num_cells = nlayers - k;
            offset = -1;
            sign_flux = -1;
          }
          int num_int_cells = 0;
          r_def running_flux_k = 0.0;
          for (int j = 1; j <= max_num_cells; ++j) {
            const int cell_idx = w3 + k - sign_flux * j + offset;
            if (running_flux_k + detj(cell_idx) > Kokkos::fabs(flux_face_k)) break;
            running_flux_k = running_flux_k + detj(cell_idx);
            num_int_cells = num_int_cells + 1;
          }
          const r_def frac_flux_face_k = sign_flux * (Kokkos::fabs(flux_face_k) - running_flux_k);
          int cell_idx = w3 + k - sign_flux * (num_int_cells + 1) + offset;
          cell_idx = Kokkos::min(Kokkos::max(cell_idx, w3), w3 + nlayers - 1);
          const r_def frac_dep_dist = frac_flux_face_k / detj(cell_idx);
          dep(base + k) = static_cast<r_def>(sign_flux * num_int_cells) + frac_dep_dist;
          const int rounding_factor = 1 - (Kokkos::abs(static_cast<int>(dep(base + k))) - num_int_cells);
          frac(base + k) = frac_flux_face_k * rounding_factor;
        }
        frac(base + nlayers) = 0.0;
        dep(base + nlayers) = 0.0;
      });
  dep_dist.set_dirty();
  frac_flux.set_dirty();
}

// Port of rotated_panel_neighbour (panel_edge_support_mod): +-1 if the
// neighbouring panel in `direction` (W, S, E, N = 0..3) is rotated, else 0.
KOKKOS_INLINE_FUNCTION int rotated_panel_neighbour(const int panel_id, const int direction) {
  // panel_neighbour: W, S, E, N for panels 1..6
  const int nb[6][4] = {{4, 6, 2, 5}, {1, 6, 3, 5}, {6, 4, 5, 2}, {6, 1, 5, 3}, {4, 1, 2, 3}, {1, 4, 3, 2}};
  const int edge = 10 * panel_id + nb[panel_id - 1][direction];
  switch (edge) {
    case 41: case 32: case 16: case 25: case 64: case 53: return 1;
    case 14: case 23: case 61: case 52: case 46: case 35: return -1;
  }
  return 0;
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
  constexpr int maxl = 256;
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
// flux_precomputations_type (unity reference)
// ---------------------------------------------------------------------------

void FluxPrecomputations::initialise_unity(Model& model, const int splitting, const int num_substeps,
                                           const Field& flux) {
  model_ = &model;
  splitting_ = splitting;
  num_substeps_ = num_substeps;
  name_ = "unity";
  const int num_split_steps = get_num_split_steps(splitting);
  num_steps_ = num_split_steps;  // a flux is given, so one substep's worth
  steps_.assign(num_steps_, Step{});
  ref_masses_.assign(num_steps_ + 1, Field());
  max_extent_computed_ = false;
  const Field& detj = get_detj_at_w3(model);
  const Field ref_field(model.fs(FsKind::W3), "ref_field");
  builtins::setval_c(ref_field, 1.0);
  ref_masses_[0] = Field(model.fs(FsKind::W3), "ref_mass");
  builtins::X_times_Y(ref_masses_[0], detj, ref_field);

  const Field flux_hori(model.fs(FsKind::W2H), "flux_hori"), flux_vert(model.fs(FsKind::W2V), "flux_vert");
  if (splitting != splitting_none) split_w2_field_ffsl(model, flux_hori, flux_vert, flux);
  for (int j = 1; j <= num_split_steps; ++j) {
    const r_def factor = get_splitting_factor(splitting, j) / static_cast<r_def>(num_substeps);
    Step& st = steps_[j - 1];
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

void FluxPrecomputations::initialise_tracer(Model& model, const int splitting, const int num_substeps,
                                            const Field& ref_field, const int max_courant_num) {
  model_ = &model;
  splitting_ = splitting;
  num_substeps_ = num_substeps;
  name_ = "tracer";
  num_steps_ = get_num_split_steps(splitting) * num_substeps;
  steps_.assign(num_steps_, Step{});
  ref_masses_.assign(num_steps_ + 1, Field());
  ref_fields_.assign(num_steps_ + 1, Field());
  // max_courant_num given: the stencil extent is known from the start.
  max_extent_ = std::min({model.meshes.prime->halo_depth(), model.settings.transport.dep_pt_stencil_extent,
                          max_courant_num});
  max_extent_computed_ = true;
  for (Step& st : steps_) {
    st.extent = st.extent_outer = max_extent_;
    st.extent_computed = st.extent_computed_outer = true;
  }
  ref_fields_[0] = Field(model.fs(FsKind::W3), "ref_field");
  builtins::setval_X(ref_fields_[0], ref_field);
  ref_masses_[0] = Field(model.fs(FsKind::W3), "ref_mass");
  builtins::X_times_Y(ref_masses_[0], get_detj_at_w3(model), ref_fields_[0]);
  initialised_ = true;
  // (the stencil extents were marked computed above and are then reset, as
  // the Fortran does at the end of its initialiser)
  for (Step& st : steps_) st.extent_computed = st.extent_computed_outer = false;
}

void FluxPrecomputations::initialise_step(const int step, const Field& flux) {
  Step& st = steps_.at(step - 1);
  st.ref_flux = Field(flux.fs_ptr(), "ref_flux");
  builtins::setval_X(st.ref_flux, flux);
}

const Field& FluxPrecomputations::ref_field(const int step) {
  Field& rf = ref_fields_.at(step - 1);
  if (!rf.is_initialised()) {
    const Field& rm = ref_mass(step);
    rf = Field(rm.fs_ptr(), "ref_field");
    builtins::X_divideby_Y(rf, rm, get_detj_at_w3(*model_));
  }
  return rf;
}

namespace {
constexpr r_def EPS_R_TRAN_PRE = 2.220446049250313e-16;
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

const Field& FluxPrecomputations::ref_flux(const int step) {
  const Field& f = steps_[step_index(step)].ref_flux;
  if (!f.is_initialised()) throw std::runtime_error("FluxPrecomputations: reference flux for step " + std::to_string(step) + " not set");
  return f;
}

const Field& FluxPrecomputations::ref_mass(const int step) {
  Field& rm = ref_masses_.at(step - 1);
  if (!rm.is_initialised()) {
    Model& model = *model_;
    rm = Field(model.fs(FsKind::W3), "ref_mass");
    const Field& prev = ref_mass(step - 1);
    const Field& flux = ref_flux(step - 1);
    const Field increment(model.fs(FsKind::W3), "increment");
    switch (flux.fs().kind()) {
      case FsKind::W2H: fv_difference(increment, flux, Difference::d2); break;
      case FsKind::W2V: fv_difference(increment, flux, Difference::z); break;
      default: throw std::runtime_error("FluxPrecomputations::ref_mass: 3D flux difference not ported");
    }
    builtins::X_minus_Y(rm, prev, increment);
    if (name_ == "tracer") {
      r_def fmin, fmax;
      builtins::field_min_max(rm, fmin, fmax);
      if (fmin < EPS_R_TRAN_PRE)
        throw std::runtime_error("The transport scheme has a detected negative or tiny value in the transport reference field");
    }
  }
  return rm;
}

void FluxPrecomputations::compute_ref_mass_x_and_y(const int step) {
  Model& model = *model_;
  Step& st = steps_[step_index(step)];
  if (get_splitting_direction(splitting_, (step - 1) % get_num_split_steps(splitting_) + 1) != Direction::h)
    throw std::runtime_error("compute_ref_mass_x_and_y: not a horizontal step");
  const Field& prev = ref_mass(step_index(step) + 1);
  const Field& flux = ref_flux(step);
  st.ref_mass_x = Field(model.fs(FsKind::W3), "ref_mass_x");
  st.ref_mass_y = Field(model.fs(FsKind::W3), "ref_mass_y");
  const Field increment_x(model.fs(FsKind::W3)), increment_y(model.fs(FsKind::W3));
  fv_difference(increment_x, flux, Difference::x);
  builtins::X_minus_Y(st.ref_mass_x, prev, increment_x);
  fv_difference(increment_y, flux, Difference::y);
  builtins::X_minus_Y(st.ref_mass_y, prev, increment_y);
}

const Field& FluxPrecomputations::ref_mass_x(const int step) {
  if (!steps_[step_index(step)].ref_mass_x.is_initialised()) compute_ref_mass_x_and_y(step);
  return steps_[step_index(step)].ref_mass_x;
}
const Field& FluxPrecomputations::ref_mass_y(const int step) {
  if (!steps_[step_index(step)].ref_mass_y.is_initialised()) compute_ref_mass_x_and_y(step);
  return steps_[step_index(step)].ref_mass_y;
}

int FluxPrecomputations::max_stencil_extent() const {
  if (max_extent_computed_) return max_extent_;
  return std::min(model_->meshes.prime->halo_depth(), model_->settings.transport.dep_pt_stencil_extent);
}

namespace {
std::string step_label(const std::string& name, const char* what, const int step) {
  char buf[16];
  std::snprintf(buf, sizeof buf, "%8d", step);
  return name + " " + what + ", step " + buf;
}
}  // namespace

void FluxPrecomputations::compute_dep_dist_inner(const int step) {
  Model& model = *model_;
  Step& st = steps_[step_index(step)];
  const Direction direction = get_splitting_direction(splitting_, (step - 1) % get_num_split_steps(splitting_) + 1);
  const Field& mass = ref_mass(step_index(step) + 1);
  const Field& flux = ref_flux(step);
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

void FluxPrecomputations::compute_dep_dist_outer(const int step) {
  Model& model = *model_;
  Step& st = steps_[step_index(step)];
  const Field& flux = ref_flux(step);
  const Field& mass_x = ref_mass_x(step);
  const Field& mass_y = ref_mass_y(step);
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

const Field& FluxPrecomputations::dep_dist(const int step, const bool outer) {
  Step& st = steps_[step_index(step)];
  if (outer && !st.dep_dist_outer.is_initialised()) compute_dep_dist_outer(step);
  if (!outer && !st.dep_dist.is_initialised()) compute_dep_dist_inner(step);
  return outer ? st.dep_dist_outer : st.dep_dist;
}
const Field& FluxPrecomputations::frac_flux(const int step, const bool outer) {
  dep_dist(step, outer);
  Step& st = steps_[step_index(step)];
  return outer ? st.frac_flux_outer : st.frac_flux;
}
const DepK& FluxPrecomputations::dep_lowest_k(const int step, const bool outer) {
  dep_dist(step, outer);
  Step& st = steps_[step_index(step)];
  return outer ? st.dep_lowest_k_outer : st.dep_lowest_k;
}
const DepK& FluxPrecomputations::dep_highest_k(const int step, const bool outer) {
  dep_dist(step, outer);
  Step& st = steps_[step_index(step)];
  return outer ? st.dep_highest_k_outer : st.dep_highest_k;
}

int FluxPrecomputations::dep_stencil_extent(const int step, const bool outer) {
  Step& st = steps_[step_index(step)];
  bool& computed = outer ? st.extent_computed_outer : st.extent_computed;
  int& extent = outer ? st.extent_outer : st.extent;
  if (computed) return extent;
  const bool share = model_->settings.transport.share_stencil_extent;
  if (max_extent_computed_ && share) {
    extent = max_extent_;
  } else {
    const Field& dep = dep_dist(step, outer);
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

// Port of get_dz_w3: the depth of each cell, from the heights of its faces.
const Field& get_dz_w3(Model& model) {
  static thread_local Model* cached_model = nullptr;
  static thread_local Field dz;
  if (cached_model != &model || !dz.is_initialised()) {
    const Field height_w2 = compute_height(model, FsKind::W2);
    dz = Field(model.fs(FsKind::W3), "dz_w3");
    const auto d = dz.data();
    const kernels::ConstData h = height_w2.data();
    const kernels::Dofmap map_w3 = dz.fs().dofmap(), map_w2 = height_w2.fs().dofmap();
    const int nlayers = dz.fs().nlayers();
    psy::for_each_cell(
        "get_dz_w3", dz.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlayers; ++k)
            d(map_w3(cell, 0) + k) = h(map_w2(cell, 5) + k) - h(map_w2(cell, 4) + k);
        });
    dz.set_dirty();
    cached_model = &model;
  }
  return dz;
}

// Port of fourth_precompute_height: weights giving the value at a cell edge
// from the cumulative mass of four neighbouring cells.
KOKKOS_INLINE_FUNCTION void fourth_precompute_height(r_def& dl_dz_1, r_def& dl_dz_2, r_def& dl_dz_3, r_def& dl_dz_4,
                                                     const r_def dz[4], const int edge_to_do) {
  r_def sum = 0.0;
  for (int i = 0; i < 4; ++i) sum = sum + dz[i];
  const r_def inv_sum_dz = 1.0 / sum;
  r_def z[5];
  z[0] = 0.0;
  for (int i = 1; i <= 4; ++i) z[i] = z[i - 1] + dz[i - 1] * inv_sum_dz;
  const r_def e = z[edge_to_do];
  const r_def e2 = e * e, e3 = e * e * e;
  dl_dz_1 = inv_sum_dz *
            (4.0 * e3 - 3.0 * (z[2] + z[3] + z[4]) * e2 + 2.0 * (z[3] * z[4] + z[2] * z[3] + z[2] * z[4]) * e -
             z[2] * z[3] * z[4]) /
            ((z[1]) * (z[1] - z[2]) * (z[1] - z[3]) * (z[1] - z[4]));
  dl_dz_2 = inv_sum_dz *
            (4.0 * e3 - 3.0 * (z[1] + z[3] + z[4]) * e2 + 2.0 * (z[3] * z[4] + z[1] * z[3] + z[1] * z[4]) * e -
             z[1] * z[3] * z[4]) /
            ((z[2]) * (z[2] - z[1]) * (z[2] - z[3]) * (z[2] - z[4]));
  dl_dz_3 = inv_sum_dz *
            (4.0 * e3 - 3.0 * (z[1] + z[2] + z[4]) * e2 + 2.0 * (z[2] * z[4] + z[1] * z[2] + z[1] * z[4]) * e -
             z[1] * z[2] * z[4]) /
            ((z[3]) * (z[3] - z[1]) * (z[3] - z[2]) * (z[3] - z[4]));
  dl_dz_4 = inv_sum_dz *
            (4.0 * e3 - 3.0 * (z[1] + z[2] + z[3]) * e2 + 2.0 * (z[2] * z[3] + z[1] * z[2] + z[1] * z[3]) * e -
             z[1] * z[2] * z[3]) /
            ((z[4]) * (z[4] - z[1]) * (z[4] - z[2]) * (z[4] - z[3]));
}

// Port of get_fourth_dl_dz (ffsl_fourth_dldz_code).
const std::array<Field, 4>& get_fourth_dl_dz(Model& model) {
  static thread_local Model* cached_model = nullptr;
  static thread_local std::array<Field, 4> dl;
  if (cached_model != &model || !dl[0].is_initialised()) {
    const Field& dz = get_dz_w3(model);
    for (Field& f : dl) f = Field(model.fs(FsKind::W2V), "fourth_dl_dz");
    const auto d1 = dl[0].data(), d2 = dl[1].data(), d3 = dl[2].data(), d4 = dl[3].data();
    const kernels::ConstData h = dz.data();
    const kernels::Dofmap map_w3 = dz.fs().dofmap(), map_w2v = dl[0].fs().dofmap();
    const int nlayers = dz.fs().nlayers();
    psy::for_each_cell(
        "ffsl_fourth_dldz", dz.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int v = map_w2v(cell, 0), w = map_w3(cell, 0);
          const auto at = [&](const int k, const int first, const int edge) {
            const r_def d[4] = {h(w + first), h(w + first + 1), h(w + first + 2), h(w + first + 3)};
            fourth_precompute_height(d1(v + k), d2(v + k), d3(v + k), d4(v + k), d, edge);
          };
          at(0, 0, 0);
          at(1, 0, 1);
          for (int k = 2; k <= nlayers - 2; ++k) at(k, k - 2, 2);
          at(nlayers - 1, nlayers - 4, 3);
          at(nlayers, nlayers - 4, 4);
        });
    for (const Field& f : dl) f.set_dirty();
    cached_model = &model;
  }
  return dl;
}

// Port of monotonic_edge for order 1 (three cells: field[k][0..2]).
KOKKOS_INLINE_FUNCTION void monotonic_edge_1(const r_def f[3], const int monotone, const r_def min_val, r_def& el,
                                             r_def& er) {
  switch (monotone) {
    case 5:  // relaxed
    case 4:  // strict
      el = Kokkos::min(Kokkos::max(f[0], f[1]), Kokkos::max(el, Kokkos::min(f[0], f[1])));
      er = Kokkos::min(Kokkos::max(f[1], f[2]), Kokkos::max(er, Kokkos::min(f[1], f[2])));
      break;
    case 6:  // positive
      el = Kokkos::max(el, 0.0);
      er = Kokkos::max(er, 0.0);
      break;
    case 7: {  // qm_pos
      const r_def t1 = 0.5 - Kokkos::copysign(0.5, (f[1] - f[0]) * (f[1] - f[2]));
      el = t1 * el + (1.0 - t1) * Kokkos::max(Kokkos::min(f[0], f[1]), Kokkos::min(el, Kokkos::max(f[0], f[1])));
      er = t1 * er + (1.0 - t1) * Kokkos::max(Kokkos::min(f[1], f[2]), Kokkos::min(er, Kokkos::max(f[1], f[2])));
      el = Kokkos::max(el, min_val);
      er = Kokkos::max(er, min_val);
      break;
    }
    default: break;
  }
}

// Port of subgrid_quadratic_recon for one point: the mean of the parabola
// through (el, fc, er) over the fraction dep of the cell.
KOKKOS_INLINE_FUNCTION r_def subgrid_quadratic_recon(const r_def dep, const r_def fc, const r_def el, const r_def er,
                                                     const int monotone) {
  r_def cm = 0, cc = 0, cp = 0;
  const r_def dep2 = dep * dep;
  switch (monotone) {
    case 1:  // none
      cp = 1.0 - 2.0 * dep + dep2;
      cc = 3.0 * dep - 2.0 * dep2;
      cm = -dep + dep2;
      break;
    case 6: {  // positive
      const r_def a1 = -4.0 * el - 2.0 * er + 6.0 * fc;
      const r_def a2 = 3.0 * el + 3.0 * er - 6.0 * fc;
      r_def tau = 0.5 + Kokkos::copysign(0.5, (2.0 * el + er - 3.0 * fc) * (el + 2.0 * er - 3.0 * fc));
      const r_def sigma = 0.5 + Kokkos::copysign(0.5, a2 * (4.0 * el * a2 - a1 * a1));
      tau = tau * (1 - sigma);
      cp = (1.0 - tau) * (1.0 - 2.0 * dep + dep2);
      cc = (1.0 - tau) * (3.0 * dep - 2.0 * dep2) + tau;
      cm = (1.0 - tau) * (-dep + dep2);
      break;
    }
    case 4: {  // strict
      const r_def tau = 0.5 + Kokkos::copysign(0.5, (2.0 * el + er - 3.0 * fc) * (el + 2.0 * er - 3.0 * fc));
      cm = (1.0 - tau) * (-dep + dep2);
      cc = tau + (1.0 - tau) * (3.0 * dep - 2.0 * dep2);
      cp = (1.0 - tau) * (1.0 - 2.0 * dep + dep2);
      break;
    }
    case 5:  // relaxed
    case 7: {
      const r_def tau = 0.5 + Kokkos::copysign(0.5, (2.0 * el + er - 3.0 * fc) * (el + 2.0 * er - 3.0 * fc));
      const r_def sigma = 0.5 + Kokkos::copysign(0.5, (fc - er) * (fc - el));
      const r_def upsilon = 0.5 + Kokkos::copysign(0.5, Kokkos::fabs(fc - el) - Kokkos::fabs(fc - er));
      const r_def ts = tau * sigma;
      const r_def tr = tau * (1.0 - sigma) * upsilon;
      const r_def tl = tau * (1.0 - sigma) * (1.0 - upsilon);
      cp = (1.0 - ts) * (1.0 - tl) * (1.0 - 2.0 * (1.0 - tr) * dep + (1.0 - 2 * tr) * dep2);
      cc = ts + (1.0 - ts) * (3.0 * tl + 3.0 * (1.0 - 2 * tl) * (1.0 - tr) * dep + (3 * tl + 3 * tr - 2) * dep2);
      cm = (1.0 - ts) * (1.0 - tr) * (-2.0 * tl + (4 * tl - 1.0) * dep + (1.0 - 2 * tl) * dep2);
      break;
    }
    default: break;
  }
  return cm * el + cc * fc + cp * er;
}

// Port of ffsl_flux_z_ppm_code.
void ffsl_flux_z_ppm(const Field& flux, const Field& frac_wind, const Field& dep_dist, const Field& field,
                     const std::array<Field, 4>& dl_dz, const Field& dz, const Field& detj, const r_def dt,
                     const int monotone, const r_def min_val, const bool log_space) {
  const auto fl = flux.data();
  const kernels::ConstData fw = frac_wind.data(), dep = dep_dist.data(), q = field.data(), d1 = dl_dz[0].data(),
                           d2 = dl_dz[1].data(), d3 = dl_dz[2].data(), d4 = dl_dz[3].data(), dzd = dz.data(),
                           mj = detj.data();
  const kernels::Dofmap map_w2v = flux.fs().dofmap(), map_w3 = field.fs().dofmap();
  const int nlayers = field.fs().nlayers();
  constexpr int maxl = 256;
  if (nlayers + 1 > maxl || nlayers < 4) throw std::runtime_error("ffsl_flux_z_ppm: unsupported number of layers");
  const r_def inv_dt = 1.0 / dt;
  psy::for_each_cell(
      "ffsl_flux_z_ppm", field.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int w3 = map_w3(cell, 0), v = map_w2v(cell, 0);
        // fourth_order_vertical_edge
        r_def mass[maxl], edge[maxl];
        for (int k = 0; k < nlayers; ++k) {
          const r_def fk = log_space ? Kokkos::log(Kokkos::max(Kokkos::fabs(q(w3 + k)), EPS_R_TRAN)) : q(w3 + k);
          mass[k] = fk * dzd(w3 + k);
        }
        // cmass(k, j): cumulative sums of four masses starting at first(k)
        for (int k = 0; k <= nlayers; ++k) {
          int first;
          if (k == 0) first = 0;
          else if (k == 1) first = 0;
          else if (k <= nlayers - 2) first = k - 2;
          else if (k == nlayers - 1) first = k - 3;
          else first = k - 4;
          // (Fortran: k = 0 starts at mass(1); k = 1 at mass(1); interior at mass(k-1); k = nlayers-1 at
          // mass(k-2); k = nlayers at mass(k-3), all 1-based.)
          const r_def c1 = mass[first];
          const r_def c2 = c1 + mass[first + 1];
          const r_def c3 = c2 + mass[first + 2];
          const r_def c4 = c3 + mass[first + 3];
          edge[k] = c1 * d1(v + k) + c2 * d2(v + k) + c3 * d3(v + k) + c4 * d4(v + k);
          if (log_space) edge[k] = Kokkos::exp(edge[k]);
        }
        for (int k = 0; k <= nlayers; ++k) fl(v + k) = 0.0;
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def displacement = dep(v + k);
          const r_def frac_dist = Kokkos::fabs(displacement - static_cast<r_def>(static_cast<int>(displacement)));
          const int sgn = static_cast<int>(Kokkos::copysign(1.0, displacement));
          const int dep_cell = k - static_cast<int>(displacement) + (1 - sgn) / 2 - 1;
          r_def fl3[3];
          fl3[1] = q(w3 + dep_cell);
          if (monotone == 1 || monotone == 6) {
            fl3[0] = fl3[1];
            fl3[2] = fl3[1];
          } else {
            const int l = Kokkos::min(Kokkos::max(dep_cell - sgn, 0), nlayers - 1);
            const int r = Kokkos::min(Kokkos::max(dep_cell + sgn, 0), nlayers - 1);
            fl3[0] = q(w3 + l);
            fl3[2] = q(w3 + r);
          }
          r_def el = edge[dep_cell + (1 - sgn) / 2];
          r_def er = edge[dep_cell + 1 - (1 - sgn) / 2];
          monotonic_edge_1(fl3, monotone, min_val, el, er);
          const r_def reconstruction = subgrid_quadratic_recon(frac_dist, fl3[1], el, er, monotone);
          const int lowest = Kokkos::min(dep_cell + 1, k) + 1, highest = Kokkos::max(dep_cell, k);
          r_def sum = 0.0;
          for (int j = lowest; j <= highest; ++j) sum = sum + q(w3 + j - 1) * mj(w3 + j - 1);
          fl(v + k) = inv_dt * (fw(v + k) * reconstruction + sgn * sum);
        }
      });
  flux.set_dirty();
}


// Port of third_precompute_height.
KOKKOS_INLINE_FUNCTION void third_precompute_height(r_def& a1, r_def& a2, r_def& a3, r_def& b1, r_def& b2, r_def& b3,
                                                    const r_def dz[3], const int cell_to_do) {
  r_def sum = 0.0;
  for (int i = 0; i < 3; ++i) sum = sum + dz[i];
  const r_def inv_sum_dz = 1.0 / sum;
  r_def z[4];
  z[0] = 0.0;
  for (int i = 1; i <= 3; ++i) z[i] = z[i - 1] + dz[i - 1] * inv_sum_dz;
  const auto w = [&](const r_def e, const int i, const int j, const int l) {
    return inv_sum_dz * (3.0 * (e * e) - 2.0 * (z[j] + z[l]) * e + z[j] * z[l]) /
           ((z[i]) * (z[i] - z[j]) * (z[i] - z[l]));
  };
  r_def e = z[cell_to_do - 1];
  b1 = w(e, 1, 2, 3);
  b2 = w(e, 2, 1, 3);
  b3 = w(e, 3, 1, 2);
  e = z[cell_to_do];
  a1 = w(e, 1, 2, 3);
  a2 = w(e, 2, 1, 3);
  a3 = w(e, 3, 1, 2);
}

// Ports of get_third_dla_dz and get_third_dlb_dz (ffsl_third_dldz_code).
struct ThirdDlDz {
  std::array<Field, 3> dla, dlb;
};
const ThirdDlDz& get_third_dl_dz(Model& model) {
  static thread_local Model* cached_model = nullptr;
  static thread_local ThirdDlDz t;
  if (cached_model != &model || !t.dla[0].is_initialised()) {
    const Field& dz = get_dz_w3(model);
    for (int i = 0; i < 3; ++i) {
      t.dla[i] = Field(model.fs(FsKind::W3), "third_dla_dz");
      t.dlb[i] = Field(model.fs(FsKind::W3), "third_dlb_dz");
    }
    const auto a1 = t.dla[0].data(), a2 = t.dla[1].data(), a3 = t.dla[2].data(), b1 = t.dlb[0].data(),
               b2 = t.dlb[1].data(), b3 = t.dlb[2].data();
    const kernels::ConstData h = dz.data();
    const kernels::Dofmap map_w3 = dz.fs().dofmap();
    const int nlayers = dz.fs().nlayers();
    psy::for_each_cell(
        "ffsl_third_dldz", dz.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int w = map_w3(cell, 0);
          const auto at = [&](const int k, const int first, const int which) {
            const r_def d[3] = {h(w + first), h(w + first + 1), h(w + first + 2)};
            third_precompute_height(a1(w + k), a2(w + k), a3(w + k), b1(w + k), b2(w + k), b3(w + k), d, which);
          };
          at(0, 0, 1);
          for (int k = 1; k <= nlayers - 2; ++k) at(k, k - 1, 2);
          at(nlayers - 1, nlayers - 3, 3);
        });
    for (int i = 0; i < 3; ++i) {
      t.dla[i].set_dirty();
      t.dlb[i].set_dirty();
    }
    cached_model = &model;
  }
  return t;
}

// Port of ffsl_flux_z_nirvana_code with monotone_above = 1.
void ffsl_flux_z_nirvana(const Field& flux, const Field& frac_wind, const Field& dep_dist, const Field& field,
                         const ThirdDlDz& dl, const Field& dz, const Field& detj, const r_def dt, const int monotone,
                         const r_def min_val, const bool log_space) {
  const auto fl = flux.data();
  const kernels::ConstData fw = frac_wind.data(), dep = dep_dist.data(), q = field.data(), a1 = dl.dla[0].data(),
                           a2 = dl.dla[1].data(), a3 = dl.dla[2].data(), b1 = dl.dlb[0].data(), b2 = dl.dlb[1].data(),
                           b3 = dl.dlb[2].data(), dzd = dz.data(), mj = detj.data();
  const kernels::Dofmap map_w2v = flux.fs().dofmap(), map_w3 = field.fs().dofmap();
  const int nlayers = field.fs().nlayers();
  constexpr int maxl = 256;
  if (nlayers + 1 > maxl || nlayers < 3) throw std::runtime_error("ffsl_flux_z_nirvana: unsupported number of layers");
  const r_def inv_dt = 1.0 / dt;
  psy::for_each_cell(
      "ffsl_flux_z_nirvana", field.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int w3 = map_w3(cell, 0), v = map_w2v(cell, 0);
        r_def mass[maxl], above[maxl], below[maxl];
        for (int k = 0; k < nlayers; ++k) {
          const r_def fk = log_space ? Kokkos::log(Kokkos::max(Kokkos::fabs(q(w3 + k)), EPS_R_TRAN)) : q(w3 + k);
          mass[k] = fk * dzd(w3 + k);
        }
        for (int k = 0; k < nlayers; ++k) {
          const int first = k == 0 ? 0 : (k <= nlayers - 2 ? k - 1 : nlayers - 3);
          const r_def c1 = mass[first], c2 = c1 + mass[first + 1], c3 = c2 + mass[first + 2];
          above[k] = c1 * a1(w3 + k) + c2 * a2(w3 + k) + c3 * a3(w3 + k);
          below[k] = c1 * b1(w3 + k) + c2 * b2(w3 + k) + c3 * b3(w3 + k);
          if (log_space) {
            above[k] = Kokkos::exp(above[k]);
            below[k] = Kokkos::exp(below[k]);
          }
        }
        for (int k = 0; k <= nlayers; ++k) fl(v + k) = 0.0;
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def displacement = dep(v + k);
          const r_def frac_dist = Kokkos::fabs(displacement - static_cast<r_def>(static_cast<int>(displacement)));
          const int sgn = static_cast<int>(Kokkos::copysign(1.0, displacement));
          const int sign_offset = (1 - sgn) / 2;
          const int dep_cell = k - static_cast<int>(displacement) + sign_offset - 1;
          r_def f3[3];
          f3[1] = q(w3 + dep_cell);
          if (monotone == 1 || monotone == 6) {
            f3[0] = f3[1];
            f3[2] = f3[1];
          } else {
            f3[0] = q(w3 + Kokkos::min(Kokkos::max(dep_cell - sgn, 0), nlayers - 1));
            f3[2] = q(w3 + Kokkos::min(Kokkos::max(dep_cell + sgn, 0), nlayers - 1));
          }
          r_def el = sign_offset * above[dep_cell] + (1 - sign_offset) * below[dep_cell];
          r_def er = (1 - sign_offset) * above[dep_cell] + sign_offset * below[dep_cell];
          monotonic_edge_1(f3, monotone, min_val, el, er);
          const r_def reconstruction = subgrid_quadratic_recon(frac_dist, f3[1], el, er, monotone);
          const int lowest = Kokkos::min(dep_cell + 1, k) + 1, highest = Kokkos::max(dep_cell, k);
          r_def sum = 0.0;
          for (int j = lowest; j <= highest; ++j) sum = sum + q(w3 + j - 1) * mj(w3 + j - 1);
          fl(v + k) = inv_dt * (fw(v + k) * reconstruction + sgn * sum);
        }
      });
  flux.set_dirty();
}

// Port of swift_inner_update_kernel: field_np1 = (field_n m_n - dt inc) / m_np1.
void swift_inner_update(const Field& field_np1, const Field& field_n, const Field& mass_np1, const Field& mass_n,
                        const Field& increment, const r_def dt) {
  const auto out = field_np1.data();
  const kernels::ConstData fn = field_n.data(), mnp1 = mass_np1.data(), mn = mass_n.data(), inc = increment.data();
  psy::for_each_dof(
      "swift_inner_update", field_np1.fs().last_dof_annexed(),
      KOKKOS_LAMBDA(const int df) { out(df) = (fn(df) * mn(df) - dt * inc(df)) / mnp1(df); });
  field_np1.set_dirty();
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
  constexpr int maxl = 256, maxs = 33;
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
  const auto out = field_np1.data();
  const kernels::ConstData fx = field_x.data(), fy = field_y.data(), mnp1 = mass_np1.data(), mx = mass_x.data(),
                           my = mass_y.data(), ix = inc_x.data(), iy = inc_y.data();
  psy::for_each_dof(
      "swift_outer_update", field_np1.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) {
        out(df) = (-0.5 * dt * ix(df) - 0.5 * dt * iy(df) + 0.5 * fx(df) * mx(df) + 0.5 * fy(df) * my(df)) / mnp1(df);
      });
  field_np1.set_dirty();
}

}  // namespace

// ---------------------------------------------------------------------------
// The transport controller's precomputations and the split transport driver
// ---------------------------------------------------------------------------

FluxPrecomputations& FfslTransport::get_ffsl_precomputations() {
  if (!unity.is_initialised()) {
    const Field wind_flux(transporting_wind.fs_ptr(), "wind_flux");
    builtins::a_times_X(wind_flux, dt_substep, transporting_wind);
    unity.initialise_unity(model, reference_splitting, num_substeps, wind_flux);
    unity.log_courant();
  }
  return unity;
}

FluxPrecomputations& FfslTransport::get_flux_precomputations() {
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
  int split_step = 1;        // of the substep (and of the whole step: one substep)
  Field field_n;             // the field at the start of the whole step
  std::vector<Field> fluxes; // per split step, for build_up_flux
};

void ffsl_vert_transport(FieldTransport& ft, Field& mass_flux, const Field& field_np1, const Field& field_n,
                         const r_def step_dt, const int order, const bool compute_field_np1) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  if (!t.ffsl_unity_3d || ft.equation_form == 3)
    throw std::runtime_error("gungho_model port: only unity 3D FFSL (not consistent) is ported in the vertical yet");
  FluxPrecomputations& fp = ft.tc.get_ffsl_precomputations();
  const int step = ft.split_step;
  // ffsl_1d_vert_flux_alg
  mass_flux = Field(model.fs(FsKind::W2V), "mass_flux");
  const Field& dep_pts_z = fp.dep_dist(step);
  const Field& frac = fp.frac_flux(step);
  const Field& detj = fp.ref_mass(step);
  const r_def min_val = ft.enforce_min_value ? ft.min_value : 0.0;
  const Field& dz = get_dz_w3(model);
  if (order == 2) {
    ffsl_flux_z_ppm(mass_flux, frac, dep_pts_z, field_n, get_fourth_dl_dz(model), dz, detj, step_dt,
                    ft.vertical_monotone, min_val, ft.log_space);
  } else if (order == 1 && !ft.reversible) {
    if (t.wind_mono_top && ft.name == "wind" && ft.vertical_monotone == 1)
      throw std::runtime_error("gungho_model port: wind_mono_top is not ported");
    ffsl_flux_z_nirvana(mass_flux, frac, dep_pts_z, field_n, get_third_dl_dz(model), dz, detj, step_dt,
                        ft.vertical_monotone, min_val, ft.log_space);
  } else {
    throw std::runtime_error("gungho_model port: this vertical FFSL order is not ported");
  }
  if (compute_field_np1) {
    const Field increment(field_n.fs_ptr(), "increment");
    const Field& mass_n = fp.ref_mass(step);
    const Field& mass_np1 = fp.ref_mass(step + 1);
    fv_difference(increment, mass_flux, Difference::z);
    swift_inner_update(field_np1, field_n, mass_np1, mass_n, increment, step_dt);
  }
}

// Port of fv_divergence_3d_code.
void fv_divergence_3d_ffsl(const Field& divergence, const Field& mass_flux, const Field& detj_w3) {
  const auto div = divergence.data();
  const kernels::ConstData flux = mass_flux.data(), detj = detj_w3.data();
  const kernels::Dofmap map_w3 = divergence.fs().dofmap(), map_w2 = mass_flux.fs().dofmap();
  const int nlayers = divergence.fs().nlayers();
  psy::for_each_cell(
      "fv_divergence_3d", divergence.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int b = map_w2(cell, 4) + k;
          div(map_w3(cell, 0) + k) = (flux(map_w2(cell, face_E) + k) - flux(map_w2(cell, face_W) + k) +
                                      flux(map_w2(cell, face_S) + k) - flux(map_w2(cell, face_N) + k) +
                                      flux(b + 1) - flux(b)) /
                                     detj(map_w3(cell, 0) + k);
        }
      });
  divergence.set_dirty();
}

// Port of ffsl_hori_splitting_alg with SWIFT splitting and unity 3D
// precomputations: an inner step in x and y separately (ffsl_hori_swift_inner_alg)
// and an outer step across (ffsl_hori_outer_alg).
void ffsl_hori_splitting(FieldTransport& ft, Field& mass_flux, const Field& field_np1, const Field& field_n,
                         const r_def step_dt, const bool compute_field_np1) {
  Model& model = ft.tc.model;
  const NamelistTransport& t = model.settings.transport;
  if (!t.ffsl_unity_3d || ft.equation_form == 3)
    throw std::runtime_error("gungho_model port: only unity 3D FFSL (not consistent) is ported in the horizontal yet");
  if (t.ffsl_splitting[ft.index] != 1) throw std::runtime_error("gungho_model port: only SWIFT FFSL splitting is ported");
  if (t.ffsl_outer_order != 1) throw std::runtime_error("gungho_model port: only ffsl_outer_order = 1 is ported");
  FluxPrecomputations& fp = ft.tc.get_ffsl_precomputations();
  const int step = ft.split_step;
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
  mass_flux = Field(model.fs(FsKind::W2H), "mass_flux");
  const Field flux(model.fs(FsKind::W2H), "flux"), flux_first(model.fs(FsKind::W2H), "flux_first");

  // --- inner step
  {
    const int dep_extent = ft.tc.get_dep_stencil_extent();
    const Field& dry_mass_n = fp.ref_mass(step);
    const Field& dry_mass_x = fp.ref_mass_x(step);
    const Field& dry_mass_y = fp.ref_mass_y(step);
    const Field& dep_dist = fp.dep_dist(step, false);
    const Field& frac = fp.frac_flux(step, false);
    const DepK& low = fp.dep_lowest_k(step, false);
    const DepK& high = fp.dep_highest_k(step, false);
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
    const Field& dry_mass_x = fp.ref_mass_x(step);
    const Field& dry_mass_y = fp.ref_mass_y(step);
    const Field& dep_dist = fp.dep_dist(step, true);
    const Field& frac = fp.frac_flux(step, true);
    const DepK& low = fp.dep_lowest_k(step, true);
    const DepK& high = fp.dep_highest_k(step, true);
    const int stencil_extent = std::min(dep_extent + extra_points + order, halo);
    const Field fx_big(field_n.fs_ptr(), "field_x_big_halo"), fy_big(field_n.fs_ptr(), "field_y_big_halo");
    builtins::setval_X(fx_big, field_x);
    builtins::setval_X(fy_big, field_y);
    ffsl_flux_xy_special_edge(model, flux, fy_big, dry_mass_y, fx_big, dry_mass_x, dep_dist, frac, low, high,
                              stencil_extent, dep_extent, ft.horizontal_monotone,
                              edge_monotone_of(ft.horizontal_monotone), min_val, step_dt);
    if (compute_field_np1) {
      const Field& dry_mass_np1 = fp.ref_mass(step + 1);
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

// Port of ffsl_control for one split step.
void ffsl_control(FieldTransport& ft, const Field& field_np1, const Field& field_n) {
  ft.tc.get_flux_precomputations();
  const Direction direction = get_splitting_direction(ft.splitting, ft.split_step);
  const r_def step_dt = get_splitting_factor(ft.splitting, ft.split_step) * ft.tc.dt_substep;
  const bool compute_adv_field =
      ft.equation_form == 2 || ft.equation_form == 3 || ft.split_step != get_num_split_steps(ft.splitting);
  if (field_n.fs().kind() == FsKind::Wtheta)
    throw std::runtime_error("gungho_model port: FFSL of Wtheta fields (shifted mesh) is not ported yet");
  Field mass_flux;
  switch (direction) {
    case Direction::v:
      ffsl_vert_transport(ft, mass_flux, field_np1, field_n, step_dt, ft.ffsl_vertical_order, compute_adv_field);
      break;
    case Direction::h:
      ffsl_hori_splitting(ft, mass_flux, field_np1, field_n, step_dt, compute_adv_field);
      break;
    case Direction::d3: throw std::runtime_error("gungho_model port: 3D FFSL is not ported");
  }
  switch (ft.equation_form) {
    case 1:
      builtins::inc_a_times_X(step_dt, mass_flux);
      end_of_conservative_step(ft, field_np1, mass_flux);
      break;
    case 2:
      // end_of_advective_step_alg
      if (ft.split_step == get_num_split_steps(ft.splitting) && ft.enforce_min_value)
        throw std::runtime_error("gungho_model port: FFSL minimum values are not ported");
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
  if (t.horizontal_method[i] != 2 || t.vertical_method[i] != 2)
    throw std::runtime_error("gungho_model port: split transport is ported for FFSL in both directions only");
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

}  // namespace gungho_model
