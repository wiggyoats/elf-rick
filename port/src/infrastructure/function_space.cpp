#include "infrastructure/function_space.hpp"

#include <cstdio>
#include "infrastructure/log.hpp"

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace lfric {
namespace {

// Port of polynomial_mod::poly1d. `i` is the zero-based node index.
r_def poly1d(int order, r_def xi, const std::vector<r_def>& x, int i) {
  r_def p = 1.0;
  for (int j = 0; j < i; ++j) p = p * (xi - x[j]) / (x[i] - x[j]);
  for (int j = i + 1; j <= order; ++j) p = p * (xi - x[j]) / (x[i] - x[j]);
  return p;
}

// Port of polynomial_mod::poly1d_deriv.
r_def poly1d_deriv(int order, r_def xi, const std::vector<r_def>& x, int i) {
  r_def deriv = 0.0;
  r_def denom = 1.0;
  for (int j = 0; j < i; ++j) denom = denom * 1.0 / (x[i] - x[j]);
  for (int j = i + 1; j <= order; ++j) denom = denom * 1.0 / (x[i] - x[j]);
  for (int k = 0; k <= order; ++k) {
    if (k == i) continue;
    r_def t = 1.0;
    for (int j = 0; j <= order; ++j)
      if (j != i && j != k) t = t * (xi - x[j]);
    deriv = deriv + t * denom;
  }
  return deriv;
}

const char* kind_name(FsKind kind) {
  switch (kind) {
    case FsKind::W0: return "W0";
    case FsKind::W1: return "W1";
    case FsKind::W2: return "W2";
    case FsKind::W2V: return "W2V";
    case FsKind::W2H: return "W2H";
    case FsKind::W3: return "W3";
    case FsKind::Wtheta: return "Wtheta";
    case FsKind::Wchi: return "Wchi";
    case FsKind::W2Broken: return "W2broken";
    case FsKind::W2HBroken: return "W2Hbroken";
  }
  return "?";
}

}  // namespace

FunctionSpace::FunctionSpace(std::shared_ptr<const Mesh> mesh, int element_order_h, int element_order_v, FsKind kind,
                             int ndata, bool ndata_first)
    : mesh_(std::move(mesh)),
      k_h_(element_order_h),
      k_v_(element_order_v),
      kind_(kind),
      ndata_(ndata),
      ndata_first_(ndata_first) {
  if (ndata_ < 1) throw std::invalid_argument("FunctionSpace: ndata must be at least 1");
  switch (kind_) {
    case FsKind::W0: case FsKind::Wtheta: case FsKind::Wchi: case FsKind::W3:
      dim_space_ = 1; dim_space_diff_ = 3; break;
    case FsKind::W1: dim_space_ = 3; dim_space_diff_ = 3; break;
    case FsKind::W2: case FsKind::W2V: case FsKind::W2H: case FsKind::W2Broken: case FsKind::W2HBroken:
      dim_space_ = 3; dim_space_diff_ = 1; break;
  }
  ndof_setup();
  basis_setup();
  dofmap_setup();
  if (ndata_ > 1) multidata_setup();
}

// The values of a multidata space: every dof of the base space becomes ndata values (see the constructor). The
// base numbering is kept for the order of dofs (owned, then annexed, then each halo depth), so every dof count
// scales by ndata, the dofmap entries become the first value of the dof, and a value's global id is
// base id * ndata + its index in the dof, which is what the halo routing matches on.
void FunctionSpace::multidata_setup() {
  const int nlayers = mesh_->nlayers();
  // Layers a column of dofs holds (layer-first layout only).
  int nl = 1;
  if (!ndata_first_) {
    if (k_h_ != 0 || k_v_ != 0 || (kind_ != FsKind::W3 && kind_ != FsKind::Wtheta))
      throw std::runtime_error("FunctionSpace: a layer-first multidata space is ported for lowest-order W3 and Wtheta");
    nl = kind_ == FsKind::Wtheta ? nlayers + 1 : nlayers;
  }
  const std::int64_t nd = ndata_;
  last_dof_owned_ *= ndata_;
  last_dof_annexed_ *= ndata_;
  for (int& l : last_dof_halo_) l *= ndata_;
  undf_ *= ndata_;
  for (int& m : dofmap_host_) m *= ndata_;
  auto host = Kokkos::create_mirror_view(dofmap_);
  for (std::size_t i = 0; i < dofmap_host_.size(); ++i) host(i / ndof_cell_, i % ndof_cell_) = dofmap_host_[i];
  Kokkos::deep_copy(dofmap_, host);

  std::vector<std::int64_t> gid(global_dof_id_.size() * nd, -1);
  for (std::size_t i = 0; i < global_dof_id_.size(); ++i) {
    if (global_dof_id_[i] < 0) continue;
    const std::int64_t k = ndata_first_ ? 0 : static_cast<std::int64_t>(i) % nl;
    for (std::int64_t d = 0; d < nd; ++d) {
      const std::int64_t m = ndata_first_ ? static_cast<std::int64_t>(i) * nd + d
                                          : (static_cast<std::int64_t>(i) - k) * nd + d * nl + k;
      gid[m] = global_dof_id_[i] * nd + d;
    }
  }
  global_dof_id_ = std::move(gid);
}

// Port of ndof_setup.
void FunctionSpace::ndof_setup() {
  const int k_h = k_h_, k_v = k_v_;
  switch (kind_) {
    case FsKind::W0:
      ndof_vert_ = 1;
      ndof_edge_h_ = k_h;
      ndof_edge_v_ = k_v;
      ndof_face_h_ = k_h * k_v;
      ndof_face_v_ = k_h * k_h;
      ndof_vol_ = k_h * k_h * k_v;
      ndof_cell_ = (k_h + 2) * (k_h + 2) * (k_v + 2);
      break;
    case FsKind::W1:
      ndof_edge_h_ = k_h + 1;
      ndof_edge_v_ = k_v + 1;
      ndof_face_h_ = (k_h + 1) * k_v + k_h * (k_v + 1);
      ndof_face_v_ = 2 * (k_h + 1) * k_h;
      ndof_vol_ = 2 * k_h * (k_h + 1) * k_v + k_h * k_h * (k_v + 1);
      ndof_cell_ = 2 * (k_h + 1) * (k_h + 2) * (k_v + 2) + (k_h + 2) * (k_h + 2) * (k_v + 1);
      break;
    case FsKind::W2:
      ndof_face_h_ = (k_h + 1) * (k_v + 1);
      ndof_face_v_ = (k_h + 1) * (k_h + 1);
      ndof_vol_ = 2 * k_h * (k_h + 1) * (k_v + 1) + (k_h + 1) * (k_h + 1) * k_v;
      ndof_cell_ = 2 * (k_h + 2) * (k_h + 1) * (k_v + 1) + (k_h + 1) * (k_h + 1) * (k_v + 2);
      break;
    case FsKind::W2H:  // the horizontal components of W2
      ndof_face_h_ = (k_h + 1) * (k_v + 1);
      ndof_vol_ = 2 * k_h * (k_h + 1) * (k_v + 1);
      ndof_cell_ = 2 * (k_h + 1) * (k_h + 2) * (k_v + 1);
      break;
    case FsKind::W2V:  // the vertical component of W2
      ndof_face_v_ = (k_h + 1) * (k_h + 1);
      ndof_vol_ = (k_h + 1) * (k_h + 1) * k_v;
      ndof_cell_ = (k_h + 1) * (k_h + 1) * (k_v + 2);
      break;
    case FsKind::W2Broken:  // the dofs of W2, all belonging to the cell volume
      ndof_vol_ = 2 * (k_h + 1) * (k_h + 2) * (k_v + 1) + (k_h + 1) * (k_h + 1) * (k_v + 2);
      ndof_cell_ = ndof_vol_;
      break;
    case FsKind::W2HBroken:  // the dofs of W2H, all belonging to the cell volume
      ndof_vol_ = 2 * (k_h + 1) * (k_h + 2) * (k_v + 1);
      ndof_cell_ = ndof_vol_;
      break;
    case FsKind::W3:
    case FsKind::Wchi:
      ndof_vol_ = (k_h + 1) * (k_h + 1) * (k_v + 1);
      ndof_cell_ = ndof_vol_;
      break;
    case FsKind::Wtheta:
      ndof_face_v_ = (k_h + 1) * (k_h + 1);
      ndof_vol_ = (k_h + 1) * (k_h + 1) * k_v;
      ndof_cell_ = (k_h + 1) * (k_h + 1) * (k_v + 2);
      break;
  }

  const int nlayers = mesh_->nlayers();
  const int ncells = mesh_->ncells_2d_with_ghost();
  const int nedges_2d = mesh_->nedges_2d();
  const int nface_g_v = ncells * (nlayers + 1);
  const int nface_g_h = nedges_2d * nlayers;
  const int nedge_g_v = mesh_->nverts_2d() * nlayers;
  const int nedge_g_h = nedges_2d * (nlayers + 1);
  const int nvert_g = mesh_->nverts();
  ndof_glob_ = ncells * nlayers * ndof_vol_ + nface_g_h * ndof_face_h_ + nface_g_v * ndof_face_v_ +
               nedge_g_h * ndof_edge_h_ + nedge_g_v * ndof_edge_v_ + nvert_g * ndof_vert_;
}

// Port of basis_setup for W0 (lowest order), W1, W2, W2V, W2H, W3, Wtheta and Wchi.
void FunctionSpace::basis_setup() {
  const int k_h = k_h_, k_v = k_v_;
  // Higher-order W0 has its dofs (dofmap, ownership, halo routing: the surface altitude's halo exchange) but no basis functions.
  if (kind_ == FsKind::W0 && (k_h != 0 || k_v != 0)) return;

  // Node sets: x1* for continuous directions, x2* for discontinuous ones.
  std::vector<r_def> x1h(k_h + 2), x1v(k_v + 2), x2h(k_h + 2), x2v(k_v + 2);
  for (int i = 1; i <= k_h + 2; ++i) x1h[i - 1] = static_cast<r_def>(i - 1) / static_cast<r_def>(k_h + 1);
  if (k_h == 0) {
    x2h[0] = 0.5;
  } else if (kind_ == FsKind::W3) {
    for (int i = 1; i <= k_h + 1; ++i) x2h[i - 1] = static_cast<r_def>(i) / static_cast<r_def>(k_h + 2);
  } else {
    for (int i = 1; i <= k_h + 1; ++i) x2h[i - 1] = static_cast<r_def>(i - 1) / static_cast<r_def>(k_h);
  }
  for (int i = 1; i <= k_v + 2; ++i) x1v[i - 1] = static_cast<r_def>(i - 1) / static_cast<r_def>(k_v + 1);
  if (k_v == 0) {
    x2v[0] = 0.5;
  } else if (kind_ == FsKind::W3) {
    for (int i = 1; i <= k_v + 1; ++i) x2v[i - 1] = static_cast<r_def>(i) / static_cast<r_def>(k_v + 2);
  } else {
    for (int i = 1; i <= k_v + 1; ++i) x2v[i - 1] = static_cast<r_def>(i - 1) / static_cast<r_def>(k_v);
  }
  x2h[k_h + 1] = 0.0;
  x2v[k_v + 1] = 0.0;

  // One-based node indices, as in the Fortran.
  const int face_idx[6] = {1, 1, k_h + 2, k_h + 2, 1, k_v + 2};
  const int j2l_face[6][3] = {{3, 2, 1}, {2, 3, 1}, {3, 2, 1}, {2, 3, 1}, {1, 2, 3}, {1, 2, 3}};

  const int ndf = ndof_cell_;
  std::vector<int> lx(ndf, 0), ly(ndf, 0), lz(ndf, 0);
  std::vector<std::array<r_def, 3>> unit_vec(ndf, {0.0, 0.0, 0.0});
  basis_order_.assign(ndf, {0, 0, 0});
  basis_index_.assign(ndf, {0, 0, 0});
  basis_nodes_.assign(ndf, {});
  basis_vector_.assign(ndf, {0.0, 0.0, 0.0});
  nodal_coords_.assign(ndf, {0.0, 0.0, 0.0});
  dof_on_vert_boundary_.assign(ndf, {1, 1});

  int idx = 0;
  auto add = [&](int jx, int jy, int jz) {
    lx[idx] = jx;
    ly[idx] = jy;
    lz[idx] = jz;
    return idx++;
  };
  auto add_face_dofs = [&](int face, int k_switch, bool with_normal) {
    for (int j1 = 1; j1 <= k_switch + 1; ++j1)
      for (int j2 = 1; j2 <= k_h + 1; ++j2) {
        const int j[3] = {j1, j2, face_idx[face]};
        const int d = add(j[j2l_face[face][0] - 1], j[j2l_face[face][1] - 1], j[j2l_face[face][2] - 1]);
        if (with_normal) unit_vec[d] = ref::normal_to_face[face];
        if (face == ref::B) dof_on_vert_boundary_[d][0] = 0;
        if (face == ref::T) dof_on_vert_boundary_[d][1] = 0;
      }
  };

  switch (kind_) {
    case FsKind::W2:
    case FsKind::W2V:
    case FsKind::W2H:
    case FsKind::W2Broken:
    case FsKind::W2HBroken: {
      // W2 has horizontal (u, v) and vertical (w) components; W2H keeps the
      // first two and W2V the last. The broken spaces have the basis
      // functions of W2 and W2H, in the same order.
      const bool horizontal = kind_ != FsKind::W2V, vertical = kind_ != FsKind::W2H && kind_ != FsKind::W2HBroken;
      if (horizontal) {
        for (int jz = 1; jz <= k_v + 1; ++jz)
          for (int jy = 1; jy <= k_h + 1; ++jy)
            for (int jx = 2; jx <= k_h + 1; ++jx) unit_vec[add(jx, jy, jz)] = ref::normal_to_face[ref::W];
        for (int jz = 1; jz <= k_v + 1; ++jz)
          for (int jy = 2; jy <= k_h + 1; ++jy)
            for (int jx = 1; jx <= k_h + 1; ++jx) unit_vec[add(jx, jy, jz)] = ref::normal_to_face[ref::S];
      }
      if (vertical)
        for (int jz = 2; jz <= k_v + 1; ++jz)
          for (int jy = 1; jy <= k_h + 1; ++jy)
            for (int jx = 1; jx <= k_h + 1; ++jx) unit_vec[add(jx, jy, jz)] = ref::normal_to_face[ref::B];
      for (int face = 0; face < ref::n_faces; ++face) {
        const bool side = face < ref::n_faces_h;
        if (side ? horizontal : vertical) add_face_dofs(face, side ? k_v : k_h, true);
      }

      for (int i = 0; i < ndf; ++i) {
        const r_def a1 = std::fabs(unit_vec[i][0]), a2 = std::fabs(unit_vec[i][1]), a3 = std::fabs(unit_vec[i][2]);
        nodal_coords_[i][0] = a1 * x1h[lx[i] - 1] + (1.0 - a1) * x2h[lx[i] - 1];
        nodal_coords_[i][1] = a2 * x1h[ly[i] - 1] + (1.0 - a2) * x2h[ly[i] - 1];
        nodal_coords_[i][2] = a3 * x1v[lz[i] - 1] + (1.0 - a3) * x2v[lz[i] - 1];
        basis_order_[i][0] = (k_h + 1) - static_cast<int>(1.0 - a1);
        basis_order_[i][1] = (k_h + 1) - static_cast<int>(1.0 - a2);
        basis_order_[i][2] = (k_v + 1) - static_cast<int>(1.0 - a3);
        basis_nodes_[i][0].resize(k_h + 2);
        basis_nodes_[i][1].resize(k_h + 2);
        basis_nodes_[i][2].resize(k_v + 2);
        for (int n = 0; n < k_h + 2; ++n) {
          basis_nodes_[i][0][n] = a1 * x1h[n] + (1.0 - a1) * x2h[n];
          basis_nodes_[i][1][n] = a2 * x1h[n] + (1.0 - a2) * x2h[n];
        }
        for (int n = 0; n < k_v + 2; ++n) basis_nodes_[i][2][n] = a3 * x1v[n] + (1.0 - a3) * x2v[n];
        basis_vector_[i] = unit_vec[i];
      }
      break;
    }
    case FsKind::W1: {
      // Edge elements: each dof points along an edge of the cube. The
      // continuous node set runs across the dof's direction and the
      // discontinuous one along it.
      const int edge_idx[12][2] = {{1, 1},       {1, 1},       {k_h + 2, 1},       {k_h + 2, 1},
                                   {1, 1},       {k_h + 2, 1}, {k_h + 2, k_h + 2}, {1, k_h + 2},
                                   {1, k_v + 2}, {1, k_v + 2}, {k_h + 2, k_v + 2}, {k_h + 2, k_v + 2}};
      const int j2l_edge[12][3] = {{2, 1, 3}, {1, 2, 3}, {2, 1, 3}, {1, 2, 3}, {2, 3, 1}, {2, 3, 1},
                                   {2, 3, 1}, {2, 3, 1}, {2, 1, 3}, {1, 2, 3}, {2, 1, 3}, {1, 2, 3}};
      // Volume dofs: x components (tangent of edge SB), then y (WB), then z (SW).
      for (int jz = 2; jz <= k_v + 1; ++jz)
        for (int jy = 2; jy <= k_h + 1; ++jy)
          for (int jx = 1; jx <= k_h + 1; ++jx) unit_vec[add(jx, jy, jz)] = ref::tangent_to_edge[ref::SB];
      for (int jz = 2; jz <= k_v + 1; ++jz)
        for (int jy = 1; jy <= k_h + 1; ++jy)
          for (int jx = 2; jx <= k_h + 1; ++jx) unit_vec[add(jx, jy, jz)] = ref::tangent_to_edge[ref::WB];
      for (int jz = 1; jz <= k_v + 1; ++jz)
        for (int jy = 2; jy <= k_h + 1; ++jy)
          for (int jx = 2; jx <= k_h + 1; ++jx) unit_vec[add(jx, jy, jz)] = ref::tangent_to_edge[ref::SW];
      // Face dofs: two components per face, along its first and second edges.
      for (int face = 0; face < ref::n_faces; ++face) {
        const int k_switch = face < ref::n_faces_h ? k_v : k_h;
        for (int pass = 0; pass < 2; ++pass)
          for (int j1 = 2 - pass; j1 <= k_switch + 1; ++j1)
            for (int j2 = 1 + pass; j2 <= k_h + 1; ++j2) {
              const int j[3] = {j1, j2, face_idx[face]};
              const int d = add(j[j2l_face[face][0] - 1], j[j2l_face[face][1] - 1], j[j2l_face[face][2] - 1]);
              unit_vec[d] = ref::tangent_to_edge[ref::edge_on_face[face][pass]];
              if (face == ref::B) dof_on_vert_boundary_[d][0] = 0;
              if (face == ref::T) dof_on_vert_boundary_[d][1] = 0;
            }
      }
      // Edge dofs
      for (int e = 0; e < ref::n_edges; ++e) {
        const bool bottom = e < ref::n_edges_2d, top = e >= ref::n_edges - ref::n_edges_2d;
        const int k_switch = bottom || top ? k_h : k_v;
        for (int j1 = 1; j1 <= k_switch + 1; ++j1) {
          const int j[3] = {j1, edge_idx[e][0], edge_idx[e][1]};
          const int d = add(j[j2l_edge[e][0] - 1], j[j2l_edge[e][1] - 1], j[j2l_edge[e][2] - 1]);
          unit_vec[d] = ref::tangent_to_edge[e];
          if (bottom) dof_on_vert_boundary_[d][0] = 0;
          if (top) dof_on_vert_boundary_[d][1] = 0;
        }
      }
      for (int i = 0; i < ndf; ++i) {
        const r_def a1 = std::fabs(unit_vec[i][0]), a2 = std::fabs(unit_vec[i][1]), a3 = std::fabs(unit_vec[i][2]);
        nodal_coords_[i][0] = a1 * x2h[lx[i] - 1] + (1.0 - a1) * x1h[lx[i] - 1];
        nodal_coords_[i][1] = a2 * x2h[ly[i] - 1] + (1.0 - a2) * x1h[ly[i] - 1];
        nodal_coords_[i][2] = a3 * x2v[lz[i] - 1] + (1.0 - a3) * x1v[lz[i] - 1];
        basis_order_[i][0] = (k_h + 1) - static_cast<int>(a1);
        basis_order_[i][1] = (k_h + 1) - static_cast<int>(a2);
        basis_order_[i][2] = (k_v + 1) - static_cast<int>(a3);
        basis_nodes_[i][0].resize(k_h + 2);
        basis_nodes_[i][1].resize(k_h + 2);
        basis_nodes_[i][2].resize(k_v + 2);
        for (int n = 0; n < k_h + 2; ++n) {
          basis_nodes_[i][0][n] = a1 * x2h[n] + (1.0 - a1) * x1h[n];
          basis_nodes_[i][1][n] = a2 * x2h[n] + (1.0 - a2) * x1h[n];
        }
        for (int n = 0; n < k_v + 2; ++n) basis_nodes_[i][2][n] = a3 * x2v[n] + (1.0 - a3) * x1v[n];
        basis_vector_[i] = unit_vec[i];
      }
      break;
    }
    case FsKind::W0: {
      // Lowest order: one dof on each vertex of the cube, in the reference
      // element's order (SWB, SEB, NEB, NWB, then the top four).
      constexpr int vertex[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                    {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
      for (const auto& v : vertex) add(1 + (k_h + 1) * v[0], 1 + (k_h + 1) * v[1], 1 + (k_v + 1) * v[2]);
      for (int i = 0; i < ndf; ++i) {
        nodal_coords_[i] = {x1h[lx[i] - 1], x1h[ly[i] - 1], x1v[lz[i] - 1]};
        basis_nodes_[i] = {x1h, x1h, x1v};
        basis_order_[i] = {k_h + 1, k_h + 1, k_v + 1};
        basis_vector_[i] = {1.0, 0.0, 0.0};
      }
      break;
    }
    case FsKind::W3:
    case FsKind::Wchi: {
      for (int jz = 1; jz <= k_v + 1; ++jz)
        for (int jy = 1; jy <= k_h + 1; ++jy)
          for (int jx = 1; jx <= k_h + 1; ++jx) add(jx, jy, jz);
      for (int i = 0; i < ndf; ++i) {
        nodal_coords_[i] = {x2h[lx[i] - 1], x2h[ly[i] - 1], x2v[lz[i] - 1]};
        basis_nodes_[i] = {x2h, x2h, x2v};
        basis_order_[i] = {k_h, k_h, k_v};
        basis_vector_[i] = {1.0, 0.0, 0.0};
      }
      break;
    }
    case FsKind::Wtheta: {
      for (int jz = 2; jz <= k_v + 1; ++jz)
        for (int jy = 1; jy <= k_h + 1; ++jy)
          for (int jx = 1; jx <= k_h + 1; ++jx) add(jx, jy, jz);
      add_face_dofs(ref::B, k_h, false);
      add_face_dofs(ref::T, k_h, false);
      for (int i = 0; i < ndf; ++i) {
        nodal_coords_[i] = {x2h[lx[i] - 1], x2h[ly[i] - 1], x1v[lz[i] - 1]};
        basis_nodes_[i] = {x2h, x2h, x1v};
        basis_order_[i] = {k_h, k_h, k_v + 1};
        basis_vector_[i] = {1.0, 1.0, 1.0};
      }
      break;
    }
    default:
      break;
  }
  if (idx != ndf) throw std::logic_error("basis_setup: dof count mismatch");
  for (int i = 0; i < ndf; ++i) basis_index_[i] = {lx[i] - 1, ly[i] - 1, lz[i] - 1};
}

std::vector<r_def> FunctionSpace::evaluate_basis(int df, const std::array<r_def, 3>& xi) const {
  const r_def p = poly1d(basis_order_[df][0], xi[0], basis_nodes_[df][0], basis_index_[df][0]) *
                  poly1d(basis_order_[df][1], xi[1], basis_nodes_[df][1], basis_index_[df][1]) *
                  poly1d(basis_order_[df][2], xi[2], basis_nodes_[df][2], basis_index_[df][2]);
  std::vector<r_def> out(dim_space_);
  for (int d = 0; d < dim_space_; ++d) out[d] = p * basis_vector_[df][d];
  return out;
}

std::vector<r_def> FunctionSpace::evaluate_diff_basis(int df, const std::array<r_def, 3>& xi) const {
  const auto& o = basis_order_[df];
  const auto& n = basis_nodes_[df];
  const auto& ix = basis_index_[df];
  const auto& v = basis_vector_[df];
  r_def dpdx[3];
  dpdx[0] = poly1d_deriv(o[0], xi[0], n[0], ix[0]) * poly1d(o[1], xi[1], n[1], ix[1]) * poly1d(o[2], xi[2], n[2], ix[2]);
  dpdx[1] = poly1d(o[0], xi[0], n[0], ix[0]) * poly1d_deriv(o[1], xi[1], n[1], ix[1]) * poly1d(o[2], xi[2], n[2], ix[2]);
  dpdx[2] = poly1d(o[0], xi[0], n[0], ix[0]) * poly1d(o[1], xi[1], n[1], ix[1]) * poly1d_deriv(o[2], xi[2], n[2], ix[2]);

  std::vector<r_def> out(dim_space_diff_, 0.0);
  if (dim_space_ == 1 && dim_space_diff_ == 3) {
    out = {dpdx[0], dpdx[1], dpdx[2]};
  } else if (dim_space_ == 3 && dim_space_diff_ == 3) {
    out[0] = dpdx[1] * v[2] - dpdx[2] * v[1];
    out[1] = dpdx[2] * v[0] - dpdx[0] * v[2];
    out[2] = dpdx[0] * v[1] - dpdx[1] * v[0];
  } else if (dim_space_ == 3 && dim_space_diff_ == 1) {
    out[0] = dpdx[0] * v[0] + dpdx[1] * v[1] + dpdx[2] * v[2];
  } else if (dim_space_ == 1 && dim_space_diff_ == 1) {
    out[0] = dpdx[2];
  }
  return out;
}

lfric::View<r_def***> FunctionSpace::basis_at(const std::vector<std::array<r_def, 3>>& points,
                                               const bool derivative) const {
  const int dim = derivative ? dim_space_diff_ : dim_space_;
  lfric::View<r_def***> out(derivative ? "diff_basis" : "basis", dim, ndof_cell_, points.size());
  auto host = Kokkos::create_mirror_view(out);
  for (std::size_t p = 0; p < points.size(); ++p)
    for (int df = 0; df < ndof_cell_; ++df) {
      const auto value = derivative ? evaluate_diff_basis(df, points[p]) : evaluate_basis(df, points[p]);
      for (int d = 0; d < dim; ++d) host(d, df, p) = value[d];
    }
  Kokkos::deep_copy(out, host);
  return out;
}

// Port of dofmap_setup. Dofs are numbered column by column in cell order;
// each mesh entity gets its dofs the first time a cell touches it. Dofs this
// process owns are numbered first; dofs owned elsewhere follow, in the order
// met (annexed dofs on owned cells, then each halo depth, then ghost cells).
// Dof ids are one-based while numbering (0 = not yet numbered, negative =
// owned elsewhere) and stored zero-based at the end.
void FunctionSpace::dofmap_setup() {
  const Mesh& mesh = *mesh_;
  const int ncells = mesh.ncells_2d_with_ghost();
  const int nlayers = mesh.nlayers();
  const int ndata = 1, ndata_offset = 1;

  // Per mesh entity: first dof id, height of its column of values, and the
  // local cell that owns it.
  struct Entity {
    int id = 0, height = 0, owner = 0;
  };
  const int nvert_layer = 2 * mesh.nverts_2d();
  const int nedge_layer = 2 * mesh.nedges_2d() + mesh.nverts_2d();
  const int nface_layer = mesh.nedges_2d() + 2 * ncells;
  const int size0 = std::max(1, ndof_vert_);
  const int size1 = std::max({1, ndof_edge_h_, ndof_edge_v_});
  const int size2 = std::max({1, ndof_face_h_, ndof_face_v_});
  const int size3 = std::max(1, ndof_vol_);
  std::vector<Entity> d0(static_cast<std::size_t>(size0) * nvert_layer);
  std::vector<Entity> d1(static_cast<std::size_t>(size1) * nedge_layer);
  std::vector<Entity> d2(static_cast<std::size_t>(size2) * nface_layer);
  std::vector<Entity> d3(static_cast<std::size_t>(size3) * ncells);
  auto at0 = [&](int idof, int id) -> Entity& { return d0[static_cast<std::size_t>(id) * size0 + idof]; };
  auto at1 = [&](int idof, int id) -> Entity& { return d1[static_cast<std::size_t>(id) * size1 + idof]; };
  auto at2 = [&](int idof, int id) -> Entity& { return d2[static_cast<std::size_t>(id) * size2 + idof]; };
  auto at3 = [&](int idof, int id) -> Entity& { return d3[static_cast<std::size_t>(id) * size3 + idof]; };

  // Which faces carry dofs for this space (setup_select_entities).
  bool face_selected[6] = {true, true, true, true, true, true};
  if (kind_ == FsKind::Wtheta || kind_ == FsKind::W2V)
    face_selected[0] = face_selected[1] = face_selected[2] = face_selected[3] = false;
  if (kind_ == FsKind::W2H || kind_ == FsKind::W2HBroken) face_selected[4] = face_selected[5] = false;

  int tot_num_inner = 0;
  for (int depth = 1; depth <= mesh.inner_depth(); ++depth) tot_num_inner += mesh.num_cells_inner(depth);

  int id_owned = 1, id_halo = -1;
  int start = 1;
  int finish = tot_num_inner + mesh.num_cells_edge() + mesh.num_cells_halo(1);
  last_dof_halo_.assign(mesh.halo_depth(), 0);

  for (int idepth = 1; idepth <= mesh.halo_depth() + 1; ++idepth) {
    for (int icell1 = start; icell1 <= finish; ++icell1) {
      const int icell = icell1 - 1;
      const bool cell_owned = mesh.is_cell_owned(icell);
      int& id_cell = cell_owned ? id_owned : id_halo;
      const int sign = cell_owned ? 1 : -1;

      // Volume dofs
      for (int idof = 0; idof < ndof_vol_; ++idof) {
        at3(idof, icell) = {id_cell, nlayers, icell};
        id_cell += sign * (ndata * nlayers);
      }

      // Dofs on horizontal faces (W, S, E, N)
      for (int iface = 0; iface < ref::n_faces_h; ++iface) {
        if (!face_selected[iface]) continue;
        const int face_id = mesh.face_on_cell(iface, icell);
        if (at2(0, face_id).id != 0) continue;
        const bool owned = mesh.is_edge_owned(iface, icell);
        int& id = owned ? id_owned : id_halo;
        for (int idof = 0; idof < ndof_face_h_; ++idof) {
          at2(idof, face_id) = {id, nlayers, mesh.edge_cell_owner(iface, icell)};
          id += (owned ? 1 : -1) * (ndata * nlayers);
        }
      }

      // Dofs on the bottom and top faces. The top face of one cell is the
      // bottom face of the cell above, so the two share a column of values.
      {
        const int id0 = id_cell;
        for (int iface = ref::n_faces_h; iface < ref::n_faces; ++iface) {
          if (!face_selected[iface]) continue;
          const int face_id = mesh.face_on_cell(iface, icell);
          if (at2(0, face_id).id == 0) {
            for (int idof = 0; idof < ndof_face_v_; ++idof) {
              at2(idof, face_id) = {id_cell, iface == ref::n_faces_h ? nlayers + 1 : 0, icell};
              id_cell += sign * (ndata * (nlayers + 1));
            }
          }
          if (iface == ref::n_faces_h)
            id_cell = id0 + sign * ndata_offset;
          else
            id_cell -= sign * ndata_offset;
        }
      }

      // Dofs on horizontal edges (bottom and top copies share a column)
      for (int iedge = 0; iedge < ref::n_edges_2d; ++iedge) {
        const int bottom = mesh.edge_on_cell(iedge, icell);
        const int top = mesh.edge_on_cell(iedge + ref::n_edges - ref::n_edges_2d, icell);
        if (at1(0, bottom).id != 0) continue;
        const bool owned = mesh.is_edge_owned(iedge, icell);
        int& id = owned ? id_owned : id_halo;
        const int s = owned ? 1 : -1;
        const int owner = mesh.edge_cell_owner(iedge, icell);
        for (int idof = 0; idof < ndof_edge_h_; ++idof) {
          at1(idof, bottom) = {id, nlayers + 1, owner};
          at1(idof, top) = {id + s * ndata_offset, 0, owner};
          id += s * (ndata * (nlayers + 1));
        }
      }

      // Dofs on vertical edges
      for (int iedge = ref::n_edges_2d; iedge < ref::n_edges - ref::n_edges_2d; ++iedge) {
        const int side = mesh.edge_on_cell(iedge, icell);
        if (at1(0, side).id != 0) continue;
        const bool owned = mesh.is_vertex_owned(iedge - ref::n_edges_2d, icell);
        int& id = owned ? id_owned : id_halo;
        for (int idof = 0; idof < ndof_edge_v_; ++idof) {
          at1(idof, side) = {id, nlayers, mesh.vertex_cell_owner(iedge - ref::n_edges_2d, icell)};
          id += (owned ? 1 : -1) * (nlayers * ndata);
        }
      }

      // Dofs on vertices
      for (int ivert = 0; ivert < ref::n_verts_2d; ++ivert) {
        const int bottom = mesh.vert_on_cell(ivert, icell);
        const int top = mesh.vert_on_cell(ivert + ref::n_verts_2d, icell);
        if (at0(0, bottom).id != 0) continue;
        const bool owned = mesh.is_vertex_owned(ivert, icell);
        int& id = owned ? id_owned : id_halo;
        const int s = owned ? 1 : -1;
        const int owner = mesh.vertex_cell_owner(ivert, icell);
        for (int idof = 0; idof < ndof_vert_; ++idof) {
          at0(idof, bottom) = {id, nlayers + 1, owner};
          at0(idof, top) = {id + s * ndata_offset, 0, owner};
          id += s * (ndata * (nlayers + 1));
        }
      }

      if (icell1 == tot_num_inner + mesh.num_cells_edge()) {
        last_dof_owned_ = id_owned - 1;
        last_dof_annexed_ = id_owned - id_halo - 2;
      }
    }
    if (idepth <= mesh.halo_depth()) last_dof_halo_[idepth - 1] = id_owned - id_halo - 2;
    start = finish + 1;
    if (idepth < mesh.halo_depth())
      finish = start + mesh.num_cells_halo(idepth + 1) - 1;
    else
      finish = start + mesh.num_cells_ghost() - 1;
  }
  // A field holds values out to the deepest halo; dofs met only on ghost
  // cells are numbered beyond that and never stored.
  undf_ = last_dof_halo_.back();

  // Gather the per-entity numbers into the cell dofmap: volume, faces, edges, vertices.
  const std::size_t n = static_cast<std::size_t>(ncells) * ndof_cell_;
  dofmap_host_.assign(n, -999);
  std::vector<int> dof_cell_owner(n, -999), dof_column_height(n, -999);
  auto local_id = [&](int id) { return id > 0 ? id : id_owned - (id + 1); };
  for (int icell = 0; icell < ncells; ++icell) {
    int dof_idx = 0;
    auto put = [&](const Entity& e) {
      if (e.id == 0) return;
      const std::size_t i = static_cast<std::size_t>(icell) * ndof_cell_ + dof_idx++;
      dofmap_host_[i] = local_id(e.id) - 1;
      dof_cell_owner[i] = e.owner;
      dof_column_height[i] = e.height;
    };
    for (int idof = 0; idof < ndof_vol_; ++idof) put(at3(idof, icell));
    for (int iface = 0; iface < ref::n_faces; ++iface) {
      const int face_id = mesh.face_on_cell(iface, icell);
      const int stop = iface < ref::n_faces_h ? ndof_face_h_ : ndof_face_v_;
      for (int idof = 0; idof < stop; ++idof) put(at2(idof, face_id));
    }
    for (int iedge = 0; iedge < ref::n_edges; ++iedge) {
      const int edge_id = mesh.edge_on_cell(iedge, icell);
      const bool horizontal = iedge < ref::n_edges_2d || iedge >= ref::n_edges - ref::n_edges_2d;
      const int stop = horizontal ? ndof_edge_h_ : ndof_edge_v_;
      for (int idof = 0; idof < stop; ++idof) put(at1(idof, edge_id));
    }
    for (int ivert = 0; ivert < ref::n_verts; ++ivert) {
      const int vert_id = mesh.vert_on_cell(ivert, icell);
      for (int idof = 0; idof < ndof_vert_; ++idof) put(at0(idof, vert_id));
    }
    if (dof_idx != ndof_cell_) throw std::logic_error("dofmap_setup: cell dof count mismatch");
  }

  dofmap_ = lfric::View<int**>("dofmap", ncells, ndof_cell_);
  auto host = Kokkos::create_mirror_view(dofmap_);
  for (int icell = 0; icell < ncells; ++icell)
    for (int df = 0; df < ndof_cell_; ++df) host(icell, df) = dofmap_host(icell, df);
  Kokkos::deep_copy(dofmap_, host);

  // Port of compute_global_dof_ids: an id for each value that is the same on
  // every process, built from the owning cell's global id, the dof's index
  // within that cell and the level.
  std::int64_t num_layers = nlayers + 1, num_dofs = ndof_cell_;
  if (k_h_ == 0 && k_v_ == 0) {
    if (kind_ == FsKind::W3) num_layers = nlayers;
    else if (kind_ == FsKind::Wtheta) num_dofs = 1;
  }
  global_dof_id_.assign(ndof_glob_, -1);
  for (int icell = 0; icell < ncells; ++icell) {
    const std::int64_t global_cell = mesh.gid_from_lid(icell);
    for (int idof = 0; idof < ndof_cell_; ++idof) {
      const std::size_t i = static_cast<std::size_t>(icell) * ndof_cell_ + idof;
      if (dof_cell_owner[i] != icell) continue;
      for (int k = 0; k < dof_column_height[i]; ++k)
        global_dof_id_[dofmap_host_[i] + k] = global_cell * num_dofs * num_layers + idof * num_layers + k;
    }
  }
}

const HaloRouting& FunctionSpace::halo_routing(const int depth) const {
  auto found = halo_routing_.find(depth);
  if (found == halo_routing_.end()) found = halo_routing_.emplace(depth, std::make_shared<HaloRouting>(*this, depth)).first;
  return *found->second;
}

// Port of stencil_dofmap_constructor / get_stencil_cells for a cross stencil.
const StencilDofmap& FunctionSpace::stencil_cross(int depth) const {
  auto found = stencil_cross_.find(depth);
  if (found != stencil_cross_.end()) return found->second;
  if (depth != 1) throw std::runtime_error("Pilot port only builds cross stencils of depth 1");
  if (mesh_->halo_depth() - depth < 0) throw std::runtime_error("Halo is too shallow for the requested stencil");

  const int ncells = mesh_->last_halo_cell(mesh_->halo_depth());
  StencilDofmap st;
  st.size = 4 * depth + 1;
  st.dofmap = lfric::View<int***>("stencil_dofmap", ncells, st.size, ndof_cell_);
  st.local_size = lfric::View<int*>("stencil_size", ncells);
  auto map_host = Kokkos::create_mirror_view(st.dofmap);
  auto size_host = Kokkos::create_mirror_view(st.local_size);

  for (int cell = 0; cell < ncells; ++cell) {
    std::vector<int> cells = {cell};
    for (int direction = 0; direction < ref::n_edges_2d; ++direction) {
      const int next = mesh_->cell_next(direction, cell);
      if (next < 0 || next >= mesh_->ncells_2d()) continue;
      bool seen = false;
      for (int c : cells) seen = seen || c == next;
      if (!seen) cells.push_back(next);
    }
    // Entries beyond the cells actually found repeat the origin cell's dofs
    // (LFRic leaves them unset); kernels are told how many are valid.
    size_host(cell) = static_cast<int>(cells.size());
    for (int i = 0; i < st.size; ++i) {
      const int source = i < static_cast<int>(cells.size()) ? cells[i] : cell;
      for (int df = 0; df < ndof_cell_; ++df) map_host(cell, i, df) = dofmap_host(source, df);
    }
  }
  Kokkos::deep_copy(st.dofmap, map_host);
  Kokkos::deep_copy(st.local_size, size_host);
  return stencil_cross_.emplace(depth, st).first->second;
}

namespace {

// Port of direction_rotation: standing in current_cell having come from
// origin_cell, the direction that is `rotation` degrees round from the way
// back. Directions are W, S, E, N = 0..3.
int direction_rotation(const Mesh& mesh, const int current_cell, const int origin_cell, const int rotation) {
  const int shift = rotation == 180 ? 2 : rotation == -90 ? 3 : 1;  // cshift by 2, -1 or 1
  int rotated_direction = -1;
  for (int direction = 0; direction < 4; ++direction)
    if (mesh.cell_next(direction, current_cell) == origin_cell) rotated_direction = (direction + shift) % 4;
  return rotated_direction;
}

}  // namespace

// Port of stencil_2D_dofmap_constructor: get_stencil_cells with one
// direction at a time, following the mesh round panel corners.
const Stencil2D& FunctionSpace::stencil_cross2d(int depth) const {
  auto found = stencil_cross2d_.find(depth);
  if (found != stencil_cross2d_.end()) return found->second;
  if (mesh_->halo_depth() - depth < 0) {
    // LFRic warns and builds the stencil anyway (cells off the halo are left out).
    char line[128];
    std::snprintf(line, sizeof line, "Attempting to create stencil: %4d of extent %4d when halo is depth is too small:%4d",
                  1600, depth, mesh_->halo_depth());
    log_event(line, LogLevel::Warning);
  }
  const Mesh& mesh = *mesh_;
  const int ncells = mesh.last_halo_cell(mesh.halo_depth());
  Stencil2D st;
  st.depth = depth;
  st.dofmap = lfric::View<int****>("stencil_2d_dofmap", ncells, 4, depth + 1, ndof_cell_);
  st.size = lfric::View<int**>("stencil_2d_size", ncells, 4);
  auto map_host = Kokkos::create_mirror_view(st.dofmap);
  auto size_host = Kokkos::create_mirror_view(st.size);
  for (int origin = 0; origin < ncells; ++origin)
    for (int branch = 0; branch < 4; ++branch) {
      std::vector<int> cells = {origin};
      int cell = origin, direction = branch;
      for (int j = 0; j < depth; ++j) {
        const int new_cell = mesh.cell_next(direction, cell);
        if (new_cell >= mesh.ncells_2d()) continue;
        if (new_cell >= 0) {
          bool seen = false;
          for (const int c : cells) seen = seen || c == new_cell;
          if (!seen) cells.push_back(new_cell);
          direction = direction_rotation(mesh, new_cell, cell, 180);
          cell = new_cell;
        }
      }
      size_host(origin, branch) = static_cast<int>(cells.size());
      // Unfound entries repeat the origin (LFRic leaves them unset).
      for (int i = 0; i <= depth; ++i) {
        const int source = i < static_cast<int>(cells.size()) ? cells[i] : origin;
        for (int df = 0; df < ndof_cell_; ++df) map_host(origin, branch, i, df) = dofmap_host(source, df);
      }
    }
  Kokkos::deep_copy(st.dofmap, map_host);
  Kokkos::deep_copy(st.size, size_host);
  return stencil_cross2d_.emplace(depth, st).first->second;
}

// Port of stencil_dofmap_constructor / get_stencil_cells for a region stencil.
const StencilDofmap& FunctionSpace::stencil_region(int depth) const {
  auto found = stencil_region_.find(depth);
  if (found != stencil_region_.end()) return found->second;
  if (mesh_->halo_depth() - depth < 0) throw std::runtime_error("Halo is too shallow for the requested stencil");

  const Mesh& mesh = *mesh_;
  const int ncells = mesh.last_halo_cell(mesh.halo_depth());
  StencilDofmap st;
  st.size = (2 * depth + 1) * (2 * depth + 1);
  st.dofmap = lfric::View<int***>("stencil_dofmap", ncells, st.size, ndof_cell_);
  st.local_size = lfric::View<int*>("stencil_size", ncells);
  auto map_host = Kokkos::create_mirror_view(st.dofmap);
  auto size_host = Kokkos::create_mirror_view(st.local_size);

  for (int origin = 0; origin < ncells; ++origin) {
    std::vector<int> cells = {origin};
    const auto add = [&](const int c) {
      if (c < 0) return;
      for (const int seen : cells)
        if (seen == c) return;
      cells.push_back(c);
    };
    for (int i = 0; i < 4; ++i) {
      int cell = origin, direction = i;
      for (int j = 0; j < depth; ++j) {
        const int new_cell = mesh.cell_next(direction, cell);
        if (new_cell >= mesh.ncells_2d()) continue;
        add(new_cell);
        if (new_cell < 0) continue;
        direction = direction_rotation(mesh, new_cell, cell, 180);
        // Branch off to the side to fill in the corners of the block.
        int branch_cell = new_cell;
        int direction_branch = direction_rotation(mesh, branch_cell, cell, -90);
        for (int k = 0; k < depth; ++k) {
          const int branch_new_cell = mesh.cell_next(direction_branch, branch_cell);
          add(branch_new_cell);
          if (branch_new_cell >= 0) {
            direction_branch = direction_rotation(mesh, branch_new_cell, branch_cell, 180);
            branch_cell = branch_new_cell;
          }
        }
        cell = new_cell;
      }
    }
    size_host(origin) = static_cast<int>(cells.size());
    // Entries beyond the cells found repeat the origin cell (LFRic leaves
    // them unset); kernels are told how many are valid.
    for (int i = 0; i < st.size; ++i) {
      const int source = i < static_cast<int>(cells.size()) ? cells[i] : origin;
      for (int df = 0; df < ndof_cell_; ++df) map_host(origin, i, df) = dofmap_host(source, df);
    }
  }
  Kokkos::deep_copy(st.dofmap, map_host);
  Kokkos::deep_copy(st.local_size, size_host);
  return stencil_region_.emplace(depth, st).first->second;
}

std::shared_ptr<const FunctionSpace> FunctionSpaceCollection::get_fs(const std::shared_ptr<const Mesh>& mesh,
                                                                     int element_order_h, int element_order_v,
                                                                     FsKind kind, int ndata, bool ndata_first) {
  if (ndata == 1) ndata_first = true;  // one value per dof has one layout
  const auto key = std::make_tuple(mesh->id(), element_order_h, element_order_v, kind, ndata, ndata_first);
  auto found = spaces_.find(key);
  if (found != spaces_.end()) return found->second;
  auto fs = std::make_shared<const FunctionSpace>(mesh, element_order_h, element_order_v, kind, ndata, ndata_first);
  spaces_.emplace(key, fs);
  return fs;
}

}  // namespace lfric
