// Function spaces: dof counts, dofmaps, nodal points, basis functions and
// stencil dofmaps. Port of function_space_mod, its constructor helper
// functions and stencil_dofmap_mod.
//
// The dofmap numbering algorithm is ported in full. Basis functions are
// ported for W2, W2V, W2H, W3, Wtheta and Wchi.
#pragma once

#include <Kokkos_Core.hpp>

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <tuple>
#include <vector>

#include "infrastructure/constants.hpp"
#include "infrastructure/halo_exchange.hpp"
#include "infrastructure/mesh.hpp"

namespace lfric {

// W2Broken and W2HBroken (LFRic's W2broken, W2Hbroken): the dofs of W2 / W2H, each cell holding its own (they
// belong to the cell volume, so no dof is shared between cells).
enum class FsKind { W0, W1, W2, W2V, W2H, W3, Wtheta, Wchi, W2Broken, W2HBroken };

struct StencilDofmap {
  int size = 0;                       // cells in the stencil (5 for a depth-1 cross)
  Kokkos::View<int***> dofmap;        // (cell, stencil cell, df), zero-based dof index
  Kokkos::View<int*> local_size;      // per cell
};

// LFRic's STENCIL(CROSS2D): from each cell, the cells along each of the four
// directions W, S, E, N separately (branch 0..3), the cell itself first.
struct Stencil2D {
  int depth = 0;
  Kokkos::View<int****> dofmap;  // (cell, branch, i = 0..depth, df), zero-based dof index
  Kokkos::View<int**> size;      // (cell, branch): cells found, the cell itself included
};

class FunctionSpace {
 public:
  // ndata > 1 makes a multidata space (LFRic's get_fs(mesh, k_h, k_v, kind, ndata, ndata_first)): every dof holds
  // `ndata` values. ndata_first: the values of a dof are adjacent, index = dof * ndata + d. Otherwise ("layer
  // first", W3 and Wtheta only) a column of nl layers holds ndata runs of nl values, index = column_start * ndata +
  // d * nl + k. In both the dofmap entry is the Fortran's map_md(1) (the first value of the dof's first layer), the
  // dof counts (undf, last_dof_*) are ndata times those of the base space, and the halo routing moves all ndata
  // values.
  FunctionSpace(std::shared_ptr<const Mesh> mesh, int element_order_h, int element_order_v, FsKind kind,
                int ndata = 1, bool ndata_first = true);

  FsKind kind() const { return kind_; }
  const Mesh& mesh() const { return *mesh_; }
  std::shared_ptr<const Mesh> mesh_ptr() const { return mesh_; }
  int nlayers() const { return mesh_->nlayers(); }
  int ncell() const { return mesh_->ncells_2d(); }  // cells in a layer, without ghosts
  int ndf() const { return ndof_cell_; }
  int element_order_h() const { return k_h_; }
  int element_order_v() const { return k_v_; }
  int ndof_interior() const { return ndof_vol_; }   // dofs inside a cell
  int ndof_face_v() const { return ndof_face_v_; }  // dofs on a top or bottom face
  int undf() const { return undf_; }                // values a field holds (owned + halos)
  int ndof_glob() const { return ndof_glob_; }
  int ndata() const { return ndata_; }
  bool ndata_first() const { return ndata_first_; }
  int dim_space() const { return dim_space_; }
  int dim_space_diff() const { return dim_space_diff_; }

  // Number of dofs up to and including each category (LFRic's last_dof_*).
  int last_dof_owned() const { return last_dof_owned_; }
  int last_dof_annexed() const { return last_dof_annexed_; }
  int last_dof_halo(int depth) const { return depth == 0 ? last_dof_annexed_ : last_dof_halo_[depth - 1]; }

  // Index of the bottom-layer value of dof `df` of `cell` (zero-based).
  const Kokkos::View<int**>& dofmap() const { return dofmap_; }
  int dofmap_host(int cell, int df) const { return dofmap_host_[static_cast<std::size_t>(cell) * ndof_cell_ + df]; }

  const std::array<r_def, 3>& nodal_coords(int df) const { return nodal_coords_[df]; }

  // 0 if dof `df` sits on the bottom (side 0) or top (side 1) boundary of the
  // cell, where boundary conditions are applied; 1 otherwise.
  int dof_on_vert_boundary(int df, int side) const { return dof_on_vert_boundary_[df][side]; }

  // Basis functions (or their derivatives) of every dof at a set of points:
  // a view indexed (component, df, point).
  Kokkos::View<r_def***> basis_at(const std::vector<std::array<r_def, 3>>& points, bool derivative) const;

  // Basis function `df` and its derivative, evaluated at reference point xi.
  std::vector<r_def> evaluate_basis(int df, const std::array<r_def, 3>& xi) const;
  std::vector<r_def> evaluate_diff_basis(int df, const std::array<r_def, 3>& xi) const;

  const StencilDofmap& stencil_cross(int depth) const;
  // The (2 depth + 1)^2 block of cells around each cell, in LFRic's order.
  // Where the mesh has no such cell (the corners of the cubed sphere) the
  // stencil is shorter; local_size says how long.
  const StencilDofmap& stencil_region(int depth) const;
  const Stencil2D& stencil_cross2d(int depth) const;

  // Global id of each locally numbered value (-1 where the owning cell is
  // not held here), and the routing that fills halos to `depth`.
  const std::vector<std::int64_t>& global_dof_id() const { return global_dof_id_; }
  const HaloRouting& halo_routing(int depth) const;

 private:
  void ndof_setup();
  void basis_setup();
  void dofmap_setup();
  void multidata_setup();

  std::shared_ptr<const Mesh> mesh_;
  int k_h_, k_v_;
  FsKind kind_;
  int ndata_ = 1;
  bool ndata_first_ = true;
  int ndof_vert_ = 0, ndof_edge_h_ = 0, ndof_edge_v_ = 0, ndof_face_h_ = 0, ndof_face_v_ = 0, ndof_vol_ = 0;
  int ndof_cell_ = 0, ndof_glob_ = 0, undf_ = 0;
  int dim_space_ = 1, dim_space_diff_ = 3;
  int last_dof_owned_ = 0, last_dof_annexed_ = 0;
  std::vector<int> last_dof_halo_;

  std::vector<int> dofmap_host_;
  Kokkos::View<int**> dofmap_;

  // Per dof: polynomial order and node index along each axis, the node sets,
  // the vector the basis points along, and the nodal point.
  std::vector<std::array<int, 3>> basis_order_, basis_index_;
  std::vector<std::array<std::vector<r_def>, 3>> basis_nodes_;
  std::vector<std::array<r_def, 3>> basis_vector_;
  std::vector<std::array<r_def, 3>> nodal_coords_;
  std::vector<std::array<int, 2>> dof_on_vert_boundary_;

  std::vector<std::int64_t> global_dof_id_;
  mutable std::map<int, StencilDofmap> stencil_cross_, stencil_region_;
  mutable std::map<int, Stencil2D> stencil_cross2d_;
  mutable std::map<int, std::shared_ptr<HaloRouting>> halo_routing_;
};

// Caches function spaces, like function_space_collection_mod.
class FunctionSpaceCollection {
 public:
  std::shared_ptr<const FunctionSpace> get_fs(const std::shared_ptr<const Mesh>& mesh, int element_order_h,
                                              int element_order_v, FsKind kind, int ndata = 1,
                                              bool ndata_first = true);
  void clear() { spaces_.clear(); }

 private:
  std::map<std::tuple<int, int, int, FsKind, int, bool>, std::shared_ptr<const FunctionSpace>> spaces_;
};

}  // namespace lfric
