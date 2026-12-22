// 2D meshes: the global mesh read from a UGRID file, its partition, and the
// local (per-process) mesh. Ports of LFRic's global_mesh_mod, the cubed-sphere
// partitioners of partition_mod (with the "auto" panel decomposition) and
// local_mesh_mod.
//
// Entity ids are zero-based; -1 means "no such cell" (LFRic's void cell).
#pragma once

#include <array>
#include <string>
#include <vector>

#include "infrastructure/constants.hpp"

namespace lfric {

struct GlobalMesh {
  std::string name;
  std::string geometry;   // "spherical" | "planar"
  std::string topology;   // "periodic" | "channel" | "non_periodic"
  std::string coord_sys;  // "ll" | "xyz"
  int npanels = 1;
  int ncells = 0, nverts = 0, nedges = 0;

  // Orientation of the mesh on the sphere, in radians: where its north pole
  // and its (longitude 0, latitude 0) point sit, and the latitude its
  // equator is stretched to. A file without the equatorial latitude leaves
  // LFRic's missing-data value in place; see read_ugrid.
  std::array<r_def, 2> north_pole{0.0, 0.0};
  std::array<r_def, 2> null_island{0.0, 0.0};
  r_def equatorial_latitude = 0.0;
  // Planar meshes: the domain's largest x and smallest y (domain_extents),
  // which the coordinates of cells across a periodic boundary are moved to.
  r_def domain_max_x = 0.0, domain_min_y = 0.0, domain_min_x = 0.0, domain_max_y = 0.0;

  // Connectivity per cell, in LFRic's W, S, E, N (edges) / SW, SE, NE, NW (vertices) order.
  std::vector<std::array<int, 4>> cell_next;
  std::vector<std::array<int, 4>> vert_on_cell;
  std::vector<std::array<int, 4>> edge_on_cell;
  // Coordinates (longitude, latitude) in radians when coord_sys is "ll".
  std::vector<std::array<r_def, 2>> vert_coords;
  std::vector<std::array<r_def, 2>> cell_coords;

  // Derived connectivity. Up to four cells meet at a vertex (three at the
  // corners of the cube) and two at an edge; unused entries are -1.
  std::vector<std::array<int, 4>> cell_on_vert;
  // The cell that "owns" each vertex and edge: the highest-numbered cell on it.
  std::vector<int> vert_cell_owner;
  std::vector<int> edge_cell_owner;

  // Port of calc_panel_width: the cells across a panel in the x direction (the C number of a cubed sphere)
  int panel_width() const;

  bool is_spherical() const { return geometry == "spherical"; }
  bool is_coord_sys_ll() const { return coord_sys == "ll"; }

  // The cell reached from `cell` by moving x_cells east then y_cells north
  // (negative values go west / south). With check_orientation the walk
  // follows the local axes across cubed-sphere panel boundaries.
  int get_cell_id(int cell, int x_cells, int y_cells, bool check_orientation = false) const;

  // Reads mesh `mesh_name` from a UGRID NetCDF file written by the LFRic mesh tools.
  static GlobalMesh read_ugrid(const std::string& filename, const std::string& mesh_name);
};

// Which global cells a process holds and how they are ordered:
// inner cells (deepest first), edge cells, then halo cells by depth.
struct Partition {
  std::vector<int> global_cell_id;
  std::vector<int> num_inner;  // per inner depth
  int num_edge = 0;
  std::vector<int> num_halo;   // per halo depth
  int num_ghost = 0;
  int npanels = 1;

  int inner_depth() const { return static_cast<int>(num_inner.size()); }
  int halo_depth() const { return static_cast<int>(num_halo.size()); }

  // How a mesh's partition is made to line up with those of the other meshes of the run it is mapped to (enforce_constraints):
  // the shares must divide the coarsest one, whose panel is mapping_factor times narrower (calc_mapping_factor).
  struct Alignment {
    int mapping_factor = 1;
    bool constrained = false;
  };

  // panel_decomposition: how a panel's ranks share it. 'auto': equal rectangles, as square as they come; 'row': the ranks split x only;
  // 'auto_nonuniform': columns of unequal numbers of ranks.
  enum class Decomposition { automatic, row, auto_nonuniform };
  static Decomposition decomposition_of(const std::string& panel_decomposition) {
    return panel_decomposition == "row" ? Decomposition::row
           : panel_decomposition == "auto_nonuniform" ? Decomposition::auto_nonuniform : Decomposition::automatic;
  }

  // Port of partitioner_cubedsphere_serial: one process owns every cell, in
  // global order.
  static Partition cubedsphere_serial(const GlobalMesh& global_mesh, int max_stencil_depth);

  // Port of partitioner_cubedsphere: the cells owned by `local_rank` of `total_ranks`, plus halo rings to
  // max_stencil_depth and one further ring of ghost cells. total_ranks must
  // be 2, 3 or a multiple of 6.
  static Partition cubedsphere(const GlobalMesh& global_mesh, int local_rank, int total_ranks,
                               int max_stencil_depth, bool generate_inner_halos, Alignment alignment,
                               Decomposition decomposition = Decomposition::automatic);
  static Partition cubedsphere(const GlobalMesh& global_mesh, int local_rank, int total_ranks, int max_stencil_depth,
                               bool generate_inner_halos) {
    return cubedsphere(global_mesh, local_rank, total_ranks, max_stencil_depth, generate_inner_halos, Alignment{});
  }

  // Port of partitioner_rectangular_panels: num_panels is 6 for the cubed
  // sphere, 1 for a planar mesh (partitioner_planar).
  static Partition rectangular_panels(const GlobalMesh& global_mesh, int num_panels, Decomposition decomposition,
                                      int local_rank, int total_ranks, int max_stencil_depth,
                                      bool generate_inner_halos, Alignment alignment);
};

// For each cell of a source (coarser) global mesh, the cells of a target
// (finer) mesh that cover it. Read from the mesh file.
struct GlobalMeshMap {
  int ntarget_x = 0, ntarget_y = 0;  // target cells per source cell in each direction
  std::vector<int> target_gid;       // [source cell][y][x], zero-based global ids
  int target(int source_gid, int x, int y) const {
    return target_gid[(static_cast<std::size_t>(source_gid) * ntarget_y + y) * ntarget_x + x];
  }
  static GlobalMeshMap read_ugrid(const std::string& filename, const std::string& source_mesh,
                                  const std::string& target_mesh);
};

struct LocalMesh {
  std::string name;
  std::array<r_def, 2> north_pole{0.0, 0.0}, null_island{0.0, 0.0};
  r_def equatorial_latitude = 0.0;
  // Planar meshes: the domain's largest x and smallest y (domain_extents),
  // which the coordinates of cells across a periodic boundary are moved to.
  r_def domain_max_x = 0.0, domain_min_y = 0.0, domain_min_x = 0.0, domain_max_y = 0.0;
  bool spherical = false;
  bool ll_coords = false;
  bool topology_periodic = false;
  int npanels = 1;
  int ncells_global = 0;

  int ncells = 0;        // cells in a layer, excluding ghosts
  int num_ghost = 0;
  int nverts = 0, nedges = 0;  // distinct vertices and edges of the local cells
  std::vector<int> num_inner, num_halo;
  int num_edge = 0;

  // Per local cell (owned, halo, then ghost). Vertices and edges have local
  // ids, numbered in the order the cells first touch them.
  std::vector<int> gid_from_lid;
  std::vector<std::array<int, 4>> cell_next;   // local cell id, -1 if not held here
  std::vector<std::array<int, 4>> vert_on_cell;
  std::vector<std::array<int, 4>> edge_on_cell;
  std::vector<int> cell_owner;                 // owning MPI rank
  // Per local vertex / edge
  std::vector<std::array<r_def, 2>> vert_coords;
  std::vector<int> vert_gid, edge_gid;
  std::vector<int> vert_cell_owner, edge_cell_owner;  // local id of the owning cell, -1 if not held here

  int lid_from_gid(int gid) const;

  int inner_depth() const { return static_cast<int>(num_inner.size()); }
  int halo_depth() const { return static_cast<int>(num_halo.size()); }
  int last_inner_cell(int depth) const;  // depth is 1-based, as in LFRic
  int last_edge_cell() const;
  int last_halo_cell(int depth) const;   // depth is 1-based; 0 gives last_edge_cell

  // owner_of_global_cell[gid] is the MPI rank that owns each global cell.
  LocalMesh(const GlobalMesh& global_mesh, const Partition& partition, const std::vector<int>& owner_of_global_cell);
  LocalMesh() = default;

  // Port of load_local_mesh: this process's mesh from a pre-partitioned file
  // (the mesh generator's <prefix>_<rank>-<ranks>.nc). cell_owner is left to
  // the caller (set_cell_owners), which needs every process's owned cells.
  static LocalMesh read_partitioned(const std::string& filename, const std::string& mesh_name);
  void set_cell_owners(const std::vector<int>& owner_of_global_cell);
  // The file's map from this mesh's cells to a target mesh's, as local ids
  // ([cell][y][x]; -1 for ghost cells, which the file leaves out).
  static std::vector<int> read_partitioned_map(const std::string& filename, const std::string& source,
                                               const std::string& target, int ncells_source, int& nx, int& ny);

 private:
  std::vector<int> lid_from_gid_;
};

}  // namespace lfric
