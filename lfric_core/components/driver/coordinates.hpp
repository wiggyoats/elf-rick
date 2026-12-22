// Mesh set-up and coordinate fields: ports of driver_mesh_mod, driver_fem_mod
// and driver_coordinates_mod for cubed-sphere meshes, with Cartesian (xyz) or
// native (alpha, beta, height) coordinates.
#pragma once

#include <Kokkos_Core.hpp>

#include <array>
#include <memory>
#include <string>

#include "infrastructure/config.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/mesh.hpp"
#include "components/science/coordinates.hpp"

namespace lfric {

struct Meshes {
  std::shared_ptr<const Mesh> prime;  // the extruded 3D mesh
  std::shared_ptr<const Mesh> twod;   // single-layer mesh on the same cells
};

// LFRic's SHIFTED mesh of `prime`: the same cells, with levels half way
// between the prime mesh's (and the bottom and top), so one more layer.
std::shared_ptr<const Mesh> make_shifted_mesh(const Config& config, const Mesh& prime);

// Reads a global mesh, partitions it between the MPI ranks and builds this
// process's 3D and 2D meshes. The mesh is the prime mesh unless named.
Meshes init_mesh(const Config& config, int stencil_depth, const std::string& mesh_name = "");

// For each cell of a coarse mesh, the cells of the next finer mesh that cover
// it: the map multigrid restriction and prolongation use.
struct MeshMap {
  int ncpc_x = 0, ncpc_y = 0;          // fine cells per coarse cell in each direction
  lfric::View<const int***> cell_map; // (coarse cell, x, y): local fine cell, -1 if not held here
};
// The mesh file of this rank, of a mesh partitioned beforehand (base_mesh prepartitioned).
std::string partitioned_mesh_file(const Config& config);
MeshMap init_mesh_map(const Config& config, const Mesh& coarse, const Mesh& fine);

struct Coordinates {
  std::array<Field, 3> chi;        // coordinate fields of the mesh
  Field panel_id;                  // cubed-sphere panel of each column
  coords::ChiTransform transform;  // how chi maps to physical space
};

// Creates the coordinate fields for a mesh. Meshes other than the prime one
// (multigrid levels) use the namelist's coord_order_nonprime.
Coordinates init_fem(const Config& config, const Meshes& meshes, FunctionSpaceCollection& spaces,
                     bool is_prime = true);

}  // namespace lfric
