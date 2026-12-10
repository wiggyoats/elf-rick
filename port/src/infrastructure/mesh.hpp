// The extruded 3D mesh. Port of the parts of LFRic's mesh_mod,
// mesh_constructor_helper_functions_mod and extrusion_mod the pilot needs.
#pragma once

#include <Kokkos_Core.hpp>

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "infrastructure/constants.hpp"
#include "infrastructure/global_mesh.hpp"
#include "infrastructure/reference_element.hpp"

namespace lfric {

enum class ExtrusionId { Prime, TwoD, Shifted };

// Uniform extrusion: eta(k) = k / nlayers. A Shifted extrusion (LFRic's
// shifted_extrusion_type) has one more layer, its levels half way between
// those of the uniform extrusion with number_of_layers - 1 layers, plus the
// bottom and top.
// How the levels are spaced (gungho_extrusion_mod): uniform, the dcmip
// stretching, or one of the UM's fixed level sets.
enum class EtaProfile { Uniform, Dcmip, Um, Specified };  // Um: the level set um_method names (um_levels.hpp)

// The extrusion namelist's eta_values (method 'specified_values': levels 1 to nlayers-1).
std::vector<r_def>& specified_eta_values();

struct UniformExtrusion {
  r_def atmosphere_bottom;
  r_def atmosphere_top;
  int number_of_layers;
  ExtrusionId id;
  EtaProfile eta_profile = EtaProfile::Uniform;
  std::string um_method;  // EtaProfile::Um: the extrusion method, e.g. "um_L70_50t_20s_80km"
};

class Mesh {
 public:
  // local_rank / total_ranks identify this process among the MPI ranks.
  Mesh(std::shared_ptr<const LocalMesh> local_mesh, const UniformExtrusion& extrusion, std::string name,
       int local_rank = 0, int total_ranks = 1);

  int id() const { return id_; }
  const std::string& name() const { return name_; }
  const LocalMesh& local_mesh() const { return *local_mesh_; }
  std::shared_ptr<const LocalMesh> local_mesh_ptr() const { return local_mesh_; }
  ExtrusionId extrusion_id() const { return extrusion_id_; }

  int nlayers() const { return nlayers_; }
  int ncells_2d() const { return ncells_2d_; }
  int ncells_2d_with_ghost() const { return ncells_2d_with_ghost_; }
  int nverts_2d() const { return nverts_2d_; }
  int nedges_2d() const { return nedges_2d_; }
  int nverts() const { return nverts_2d_ * (nlayers_ + 1); }
  const std::vector<r_def>& dz() const { return dz_; }
  const std::vector<r_def>& eta() const { return eta_; }  // the levels' eta (extrusion get_eta)

  bool is_spherical() const { return local_mesh_->spherical; }
  bool is_topology_periodic() const { return local_mesh_->topology_periodic; }

  // Partition structure (depths are 1-based, as in LFRic).
  int inner_depth() const { return local_mesh_->inner_depth(); }
  int halo_depth() const { return local_mesh_->halo_depth(); }
  int num_cells_inner(int depth) const { return local_mesh_->num_inner[depth - 1]; }
  int num_cells_edge() const { return local_mesh_->num_edge; }
  int num_cells_halo(int depth) const { return local_mesh_->num_halo[depth - 1]; }
  int num_cells_ghost() const { return local_mesh_->num_ghost; }
  int last_edge_cell() const { return local_mesh_->last_edge_cell(); }
  int last_halo_cell(int depth) const { return local_mesh_->last_halo_cell(depth); }
  int gid_from_lid(int cell) const { return local_mesh_->gid_from_lid[cell]; }

  // Ownership. A shared vertex or edge belongs to the process that owns the
  // highest-numbered cell on it.
  bool is_cell_owned(int cell) const { return local_mesh_->cell_owner[cell] == local_rank_; }
  bool is_edge_owned(int edge, int cell) const { return edge_ownership_[cell][edge] == local_rank_; }
  bool is_vertex_owned(int vert, int cell) const { return vertex_ownership_[cell][vert] == local_rank_; }
  // Local id of the cell that owns the entity (-1 if that cell is not held here).
  int edge_cell_owner(int edge, int cell) const { return edge_cell_owner_[cell][edge]; }
  int vertex_cell_owner(int vert, int cell) const { return vert_cell_owner_[cell][vert]; }

  // Connectivity of the bottom-layer cells. Horizontal neighbour (-1 if none).
  int cell_next(int face, int cell) const { return cell_next_[cell][face]; }
  int face_on_cell(int face, int cell) const { return face_on_cell_[cell][face]; }
  int edge_on_cell(int edge, int cell) const { return edge_on_cell_[cell][edge]; }
  int vert_on_cell(int vert, int cell) const { return vert_on_cell_[cell][vert]; }

  // Coordinates of the 8 vertices of each cell in a column:
  // coords[(layer * 8 + vertex) * 3 + axis].
  void get_column_coords(int cell, std::vector<r_def>& coords) const;

  // Colouring for thread-safe loops that write to shared dofs. No two cells
  // of one colour share a vertex. (Own greedy algorithm, not a port of
  // mesh_colouring_mod.)
  int ncolours() const { return static_cast<int>(cells_in_colour_.size()); }
  const Kokkos::View<int*>& cells_in_colour(int colour) const { return cells_in_colour_[colour]; }

 private:
  void extrude();
  void build_connectivity();
  void build_colouring();
  void build_ownership(int total_ranks);

  int id_;
  int local_rank_;
  std::string name_;
  std::shared_ptr<const LocalMesh> local_mesh_;
  ExtrusionId extrusion_id_;
  int nlayers_, ncells_2d_, ncells_2d_with_ghost_, nverts_2d_, nedges_2d_;
  r_def domain_base_height_, domain_depth_;
  std::vector<r_def> eta_, dz_;
  std::vector<std::array<int, 4>> cell_next_;
  std::vector<std::array<int, 8>> vert_on_cell_;
  std::vector<std::array<int, 6>> face_on_cell_;
  std::vector<std::array<int, 12>> edge_on_cell_;
  std::vector<std::array<r_def, 3>> vertex_coords_;
  std::vector<std::array<int, 4>> vertex_ownership_, edge_ownership_;  // owning rank
  std::vector<std::array<int, 4>> vert_cell_owner_, edge_cell_owner_;  // owning local cell
  std::vector<Kokkos::View<int*>> cells_in_colour_;
};

}  // namespace lfric
