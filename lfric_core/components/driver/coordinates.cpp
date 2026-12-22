#include "components/driver/coordinates.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/reference_element.hpp"
#include "components/science/coordinates.hpp"
#include "components/science/kernels.hpp"

namespace lfric {

// The level spacing of the configured extrusion method.
EtaProfile eta_profile_of(const Config& config) {
  switch (config.extrusion.method) {
    case ExtrusionMethod::Dcmip: return EtaProfile::Dcmip;
    case ExtrusionMethod::Um: return EtaProfile::Um;
    case ExtrusionMethod::SpecifiedValues: return EtaProfile::Specified;
    default: return EtaProfile::Uniform;
  }
}

// The pre-partitioned mesh file of this process (driver_mesh_mod):
// <prefix>_<rank, zero-padded to the width of the rank count>-<ranks>.nc.
std::string partitioned_mesh_file(const Config& config) {
  const int total_ranks = parallel::size();
  const int n_digit = static_cast<int>(std::log10(static_cast<double>(total_ranks))) + 1;
  char rank[32];
  std::snprintf(rank, sizeof rank, "%0*d", n_digit, parallel::rank());
  return config.base_mesh.file_prefix + "_" + rank + "-" + std::to_string(total_ranks) + ".nc";
}

namespace {
// calc_mapping_factor over the run's meshes, and create_local_mesh's constraint (any map between meshes, and check_partitions). The meshes are
// read once for their width.
Partition::Alignment alignment_of(const Config& config, const std::string& filename, const GlobalMesh& mesh) {
  if (config.partitioning.mapped_meshes.size() < 2) return {};
  static std::map<std::string, int> widths;
  int shortest = mesh.panel_width();
  for (const std::string& name : config.partitioning.mapped_meshes) {
    const std::string key = filename + ":" + name;
    auto it = widths.find(key);
    if (it == widths.end()) it = widths.emplace(key, name == mesh.name ? mesh.panel_width() : GlobalMesh::read_ugrid(filename, name).panel_width()).first;
    shortest = std::min(shortest, it->second);
  }
  return {std::max(1, mesh.panel_width() / shortest), true};
}
}  // namespace

Meshes init_mesh(const Config& config, const int stencil_depth, const std::string& mesh_name) {
  if (config.base_mesh.prepartitioned) {
    // load_local_mesh: the local mesh, halos included, comes from the file.
    const std::string name = mesh_name.empty() ? config.base_mesh.prime_mesh_name : mesh_name;
    auto local = std::make_shared<LocalMesh>(LocalMesh::read_partitioned(partitioned_mesh_file(config), name));
    std::vector<int> mine(local->ncells_global, -1), owner(local->ncells_global, -1);
    for (int i = 0; i < local->last_edge_cell(); ++i) mine[local->gid_from_lid[i]] = parallel::rank();
    MPI_Allreduce(mine.data(), owner.data(), local->ncells_global, MPI_INT, MPI_MAX, parallel::comm());
    local->set_cell_owners(owner);
    if (local->halo_depth() < stencil_depth)
      throw std::runtime_error("The pre-partitioned mesh's halo is shallower than the model needs");
    const r_def domain_bottom = config.base_mesh.geometry == Geometry::Planar ? 0.0 : config.planet.scaled_radius;
    const UniformExtrusion extrusion{domain_bottom, config.extrusion.domain_height, config.extrusion.number_of_layers,
                                     ExtrusionId::Prime, eta_profile_of(config), config.extrusion.um_method};
    const UniformExtrusion extrusion_2d{domain_bottom, domain_bottom, 1, ExtrusionId::TwoD};
    Meshes meshes;
    const std::shared_ptr<const LocalMesh> lm = local;
    meshes.prime = std::make_shared<const Mesh>(lm, extrusion, name, parallel::rank(), parallel::size());
    meshes.twod = std::make_shared<const Mesh>(lm, extrusion_2d, name + "_2d", parallel::rank(), parallel::size());
    log_event("   ... \"" + meshes.prime->name() + "\"(id:" + std::to_string(meshes.prime->id()) + ") based on mesh \"" +
              name + "\"");
    log_event("   ... \"" + meshes.twod->name() + "\"(id:" + std::to_string(meshes.twod->id()) + ") based on mesh \"" +
              name + "\"");
    return meshes;
  }
  if (config.base_mesh.topology != Topology::Periodic && config.base_mesh.topology != Topology::NonPeriodic)
    throw std::runtime_error("Pilot port supports periodic and non-periodic meshes only");
  // partitioner_planar for planar meshes and for those that ask for it (limited areas on the sphere), else the
  // cubed-sphere partitioners
  const bool planar = config.base_mesh.geometry == Geometry::Planar || config.partitioning.partitioner == "planar";
  const int total_ranks = parallel::size();
  const int local_rank = parallel::rank();

  // Every process reads the whole 2D mesh and works out its own share.
  const std::string filename = config.base_mesh.file_prefix + ".nc";
  const GlobalMesh global_mesh =
      GlobalMesh::read_ugrid(filename, mesh_name.empty() ? config.base_mesh.prime_mesh_name : mesh_name);
  const Partition::Alignment alignment = total_ranks == 1 ? Partition::Alignment{} : alignment_of(config, filename, global_mesh);
  // partitioner_planar for planar meshes (also on one process), else the
  // cubed-sphere partitioners.
  const Partition partition =
      planar ? Partition::rectangular_panels(global_mesh, 1, Partition::decomposition_of(config.partitioning.panel_decomposition),
                                             local_rank, total_ranks, stencil_depth,
                                             config.partitioning.generate_inner_halos, alignment)
      : total_ranks == 1 ? Partition::cubedsphere_serial(global_mesh, stencil_depth)
                         : Partition::cubedsphere(global_mesh, local_rank, total_ranks, stencil_depth,
                                                  config.partitioning.generate_inner_halos, alignment,
                                                  Partition::decomposition_of(config.partitioning.panel_decomposition));

  // Which rank owns each global cell. (LFRic finds the owners of its halo
  // cells with a halo exchange; here the processes pool their owned lists.)
  std::vector<int> mine(global_mesh.ncells, -1), owner(global_mesh.ncells, -1);
  const int num_owned = static_cast<int>(partition.global_cell_id.size()) - partition.num_ghost -
                        std::accumulate(partition.num_halo.begin(), partition.num_halo.end(), 0);
  for (int i = 0; i < num_owned; ++i) mine[partition.global_cell_id[i]] = local_rank;
  MPI_Allreduce(mine.data(), owner.data(), global_mesh.ncells, MPI_INT, MPI_MAX, parallel::comm());
  for (int cell_owner : owner)
    if (cell_owner < 0) throw std::runtime_error("Partitioning left a cell without an owner");
  const auto local_mesh = std::make_shared<const LocalMesh>(global_mesh, partition, owner);

  // The bottom of the domain: the planet's surface on the sphere, 0 on a plane.
  const r_def domain_bottom = config.base_mesh.geometry == Geometry::Planar ? 0.0 : config.planet.scaled_radius;
  const UniformExtrusion extrusion{domain_bottom, config.extrusion.domain_height, config.extrusion.number_of_layers,
                                   ExtrusionId::Prime, eta_profile_of(config), config.extrusion.um_method};
  const UniformExtrusion extrusion_2d{domain_bottom, domain_bottom, 1, ExtrusionId::TwoD};

  Meshes meshes;
  meshes.prime = std::make_shared<const Mesh>(local_mesh, extrusion, global_mesh.name, local_rank, total_ranks);
  meshes.twod = std::make_shared<const Mesh>(local_mesh, extrusion_2d, global_mesh.name + "_2d", local_rank, total_ranks);
  log_event("   ... \"" + meshes.prime->name() + "\"(id:" + std::to_string(meshes.prime->id()) + ") based on mesh \"" +
            global_mesh.name + "\"");
  log_event("   ... \"" + meshes.twod->name() + "\"(id:" + std::to_string(meshes.twod->id()) + ") based on mesh \"" +
            global_mesh.name + "\"");
  return meshes;
}


std::shared_ptr<const Mesh> make_shifted_mesh(const Config& config, const Mesh& prime) {
  const r_def domain_bottom = config.base_mesh.geometry == Geometry::Planar ? 0.0 : config.planet.scaled_radius;
  const UniformExtrusion extrusion{domain_bottom, config.extrusion.domain_height,
                                   config.extrusion.number_of_layers + 1, ExtrusionId::Shifted,
                                   eta_profile_of(config), config.extrusion.um_method};
  return std::make_shared<const Mesh>(prime.local_mesh_ptr(), extrusion, prime.name() + "_shifted", parallel::rank(),
                                      parallel::size());
}

// Port of runtime_partition_mod's load_map: turn the file's map between global
// cell ids into one between this process's local cell ids.
MeshMap init_mesh_map(const Config& config, const Mesh& coarse, const Mesh& fine) {
  const LocalMesh& source = coarse.local_mesh();
  const LocalMesh& target = fine.local_mesh();
  if (config.base_mesh.prepartitioned) {
    const int ncells = static_cast<int>(source.gid_from_lid.size());
    int nx = 0, ny = 0;
    const std::vector<int> local =
        LocalMesh::read_partitioned_map(partitioned_mesh_file(config), source.name, target.name, ncells, nx, ny);
    lfric::View<int***> map("cell_map", ncells, nx, ny);
    const auto host = Kokkos::create_mirror_view(map);
    for (int n = 0; n < ncells; ++n)
      for (int y = 0; y < ny; ++y)
        for (int x = 0; x < nx; ++x) host(n, x, y) = local[(static_cast<std::size_t>(n) * ny + y) * nx + x];
    Kokkos::deep_copy(map, host);
    MeshMap out;
    out.ncpc_x = nx;
    out.ncpc_y = ny;
    out.cell_map = map;
    return out;
  }
  const GlobalMeshMap global =
      GlobalMeshMap::read_ugrid(config.base_mesh.file_prefix + ".nc", source.name, target.name);
  const int ncells = static_cast<int>(source.gid_from_lid.size());
  lfric::View<int***> map("cell_map", ncells, global.ntarget_x, global.ntarget_y);
  const auto host = Kokkos::create_mirror_view(map);
  for (int n = 0; n < ncells; ++n)
    for (int y = 0; y < global.ntarget_y; ++y)
      for (int x = 0; x < global.ntarget_x; ++x)
        host(n, x, y) = target.lid_from_gid(global.target(source.gid_from_lid[n], x, y));
  Kokkos::deep_copy(map, host);
  MeshMap out;
  out.ncpc_x = global.ntarget_x;
  out.ncpc_y = global.ntarget_y;
  out.cell_map = map;
  return out;
}

namespace {

// Port of assign_coordinate_xyz for one column: interpolate the cell's vertex
// positions to the coordinate dofs, then project onto the sphere at the
// height of each dof.
void assign_coordinate_xyz(const int nlayers, const int ndf, const FunctionSpace& fs, const int cell,
                           const std::vector<r_def>& dz, std::vector<r_def>& chi_1, std::vector<r_def>& chi_2,
                           std::vector<r_def>& chi_3, const std::vector<r_def>& column_coords, const bool spherical,
                           const r_def scaled_radius, const bool periodic_planar = false, const r_def domain_x = 0.0,
                           const r_def domain_y = 0.0) {
  r_def radius_correction = 1.0;
  r_def height_below = 0.0;  // sum(dz(1:k))
  // Reference-element vertex order: SWB, SEB, NEB, NWB, SWT, SET, NET, NWT.
  constexpr int SWB = 0, SEB = 1, NEB = 2, NWB = 3, SWT = 4, SET = 5, NET = 6;
  for (int k = 0; k < nlayers; ++k) {
    r_def local[8 * 3];
    for (int i = 0; i < 24; ++i) local[i] = column_coords[static_cast<std::size_t>(k) * 8 * 3 + i];
    if (periodic_planar) {
      // A column across a periodic boundary: its east vertices take the
      // domain's largest x, its south vertices the smallest y.
      if (local[SEB * 3 + 0] < local[SWB * 3 + 0])
        for (const int v : {SEB, NEB, SET, NET}) local[v * 3 + 0] = domain_x;
      if (local[SWB * 3 + 1] > local[NWB * 3 + 1])
        for (const int v : {SWB, SEB, SWT, SET}) local[v * 3 + 1] = domain_y;
    }
    const r_def* vertex = local;
    for (int df = 0; df < ndf; ++df) {
      const auto& node = fs.nodal_coords(df);
      r_def x = 0.0, y = 0.0, z = 0.0;
      for (int vert = 0; vert < ref::n_verts; ++vert) {
        const auto& hat = ref::vertex_coords[vert];
        const r_def interp_weight = (1.0 - std::fabs(hat[0] - node[0])) * (1.0 - std::fabs(hat[1] - node[1])) *
                                    (1.0 - std::fabs(hat[2] - node[2]));
        x = x + interp_weight * vertex[vert * 3 + 0];
        y = y + interp_weight * vertex[vert * 3 + 1];
        z = z + interp_weight * vertex[vert * 3 + 2];
      }
      if (spherical) {
        radius_correction = scaled_radius + height_below + node[2] * dz[k];
        radius_correction = radius_correction / std::sqrt(x * x + y * y + z * z);
      }
      const int dfk = fs.dofmap_host(cell, df) + k;
      chi_1[dfk] = x * radius_correction;
      chi_2[dfk] = y * radius_correction;
      chi_3[dfk] = z * radius_correction;
    }
    height_below += dz[k];
  }
}

// Port of assign_coordinate_alphabetaz for one column: each vertex of the
// cell is converted to (alpha, beta, radius) on the cell's own panel and the
// results are interpolated to the coordinate dofs.
void assign_coordinate_alphabetaz(const int nlayers, const int ndf, const FunctionSpace& fs, const int cell,
                                  std::vector<r_def>& chi_1, std::vector<r_def>& chi_2, std::vector<r_def>& chi_3,
                                  const std::vector<r_def>& column_coords, const r_def stretch_factor, const int panel,
                                  const r_def scaled_radius) {
  for (int k = 0; k < nlayers; ++k) {
    const r_def* vertex = &column_coords[static_cast<std::size_t>(k) * 8 * 3];
    for (int df = 0; df < ndf; ++df) {
      const auto& node = fs.nodal_coords(df);
      r_def alpha = 0.0, beta = 0.0, radius = 0.0;
      for (int vert = 0; vert < ref::n_verts; ++vert) {
        const auto& hat = ref::vertex_coords[vert];
        const r_def interp_weight = (1.0 - std::fabs(hat[0] - node[0])) * (1.0 - std::fabs(hat[1] - node[1])) *
                                    (1.0 - std::fabs(hat[2] - node[2]));
        r_def v_xyz[3] = {vertex[vert * 3 + 0], vertex[vert * 3 + 1], vertex[vert * 3 + 2]};
        if (std::fabs(stretch_factor - 1.0) > coords::EPS) {
          r_def native[3] = {0.0, 0.0, 0.0};
          coords::inverse_schmidt_transform_xyz(v_xyz, stretch_factor, native);
          for (int a = 0; a < 3; ++a) v_xyz[a] = native[a];
        }
        r_def v_a, v_b, v_r;
        coords::xyz2alphabetar(v_xyz[0], v_xyz[1], v_xyz[2], panel, v_a, v_b, v_r);
        alpha = alpha + interp_weight * v_a;
        beta = beta + interp_weight * v_b;
        radius = radius + interp_weight * v_r;
      }
      const int dfk = fs.dofmap_host(cell, df) + k;
      chi_1[dfk] = alpha;
      chi_2[dfk] = beta;
      chi_3[dfk] = radius - scaled_radius;
    }
  }
}

// Port of assign_coordinate_lonlatz for one column: each vertex is taken back to the mesh's own frame (the inverse
// of the rotation) and converted to longitude, latitude and radius, and those are interpolated to the coordinate
// dofs; a layer whose longitudes span more than pi has its negative ones moved up by 2 pi.
void assign_coordinate_lonlatz(const int nlayers, const int ndf, const FunctionSpace& fs, const int cell,
                               std::vector<r_def>& chi_1, std::vector<r_def>& chi_2, std::vector<r_def>& chi_3,
                               const std::vector<r_def>& column_coords, const bool to_rotate,
                               const r_def inverse_rot_matrix[3][3], const r_def scaled_radius) {
  for (int k = 0; k < nlayers; ++k) {
    const r_def* vertex = &column_coords[static_cast<std::size_t>(k) * 8 * 3];
    r_def min_lon = 2.0 * PI, max_lon = -2.0 * PI;
    for (int df = 0; df < ndf; ++df) {
      const int dfk = fs.dofmap_host(cell, df) + k;
      const auto& node = fs.nodal_coords(df);
      r_def longitude = 0.0, latitude = 0.0, radius = 0.0;
      for (int vert = 0; vert < ref::n_verts; ++vert) {
        const auto& hat = ref::vertex_coords[vert];
        const r_def interp_weight = (1.0 - std::fabs(hat[0] - node[0])) * (1.0 - std::fabs(hat[1] - node[1])) *
                                    (1.0 - std::fabs(hat[2] - node[2]));
        r_def v_xyz[3] = {vertex[vert * 3 + 0], vertex[vert * 3 + 1], vertex[vert * 3 + 2]};
        if (to_rotate) {
          r_def w[3];
          coords::matvec3(inverse_rot_matrix, v_xyz, w);
          for (int a = 0; a < 3; ++a) v_xyz[a] = w[a];
        }
        r_def v_lon, v_lat, v_r;
        coords::xyz2llr(v_xyz[0], v_xyz[1], v_xyz[2], v_lon, v_lat, v_r);
        longitude = longitude + interp_weight * v_lon;
        latitude = latitude + interp_weight * v_lat;
        radius = radius + interp_weight * v_r;
      }
      chi_1[dfk] = longitude;
      chi_2[dfk] = latitude;
      chi_3[dfk] = radius - scaled_radius;
      min_lon = std::min(longitude, min_lon);
      max_lon = std::max(longitude, max_lon);
    }
    if (max_lon - min_lon > PI)
      for (int df = 0; df < ndf; ++df) {
        const int dfk = fs.dofmap_host(cell, df) + k;
        if (chi_1[dfk] < 0.0) chi_1[dfk] = chi_1[dfk] + 2.0 * PI;
      }
  }
}

void copy_to_field(const std::vector<r_def>& values, const Field& field) {
  auto host = Kokkos::create_mirror_view(field.data());
  for (std::size_t i = 0; i < values.size(); ++i) host(i) = values[i];
  Kokkos::deep_copy(field.data(), host);
}

}  // namespace

Coordinates init_fem(const Config& config, const Meshes& meshes, FunctionSpaceCollection& spaces,
                     const bool is_prime) {
  log_event("FEM specifics: creating function spaces...");
  const Mesh& mesh = *meshes.prime;
  const LocalMesh& local_mesh = mesh.local_mesh();
  const bool xyz = config.finite_element.coord_system == CoordSystem::XYZ;
  Coordinates out;

  // Port of init_chi_transforms: is the mesh stretched or rotated?
  const r_def equator = local_mesh.equatorial_latitude;
  // On a plane the coordinates are Cartesian whatever coord_system says.
  out.transform.xyz = xyz || config.base_mesh.geometry == Geometry::Planar;
  out.transform.scaled_radius = config.planet.scaled_radius;
  // (Planar meshes are neither stretched nor rotated.)
  const bool spherical = mesh.is_spherical();
  out.transform.to_stretch = spherical && std::fabs(equator) > coords::EPS;
  out.transform.stretch_factor = std::sqrt((1.0 - std::sin(equator)) / (1.0 + std::sin(equator)));
  const bool to_rotate = spherical && (std::fabs(local_mesh.north_pole[1] - PI / 2.0) > coords::EPS ||
                         std::fabs(local_mesh.null_island[0]) > coords::EPS ||
                         std::fabs(local_mesh.null_island[1]) > coords::EPS);
  // A spherical mesh that is not periodic holds longitude and latitude (a limited area); the port rotates those only
  out.transform.lonlat = spherical && !out.transform.xyz && !mesh.is_topology_periodic();
  if (out.transform.lonlat && !local_mesh.ll_coords)
    throw std::runtime_error("Pilot port: a non-periodic spherical mesh must be in longitude and latitude");
  if (to_rotate && !out.transform.lonlat)
    throw std::runtime_error("Pilot port does not support rotated cubed-sphere meshes");
  out.transform.to_rotate = to_rotate;
  if (to_rotate) coords::mesh_rotation_matrix(local_mesh.north_pole[0], local_mesh.north_pole[1], out.transform.rot);

  const auto pid_fs = spaces.get_fs(meshes.twod, 0, 0, FsKind::W3);
  out.panel_id = Field(pid_fs, "panel_id");

  int coord_order = is_prime ? config.finite_element.coord_order : config.finite_element.coord_order_nonprime;
  FsKind chi_space = FsKind::Wchi;
  switch (config.finite_element.coord_space) {
    case CoordSpace::W0:
      if (!xyz) throw std::runtime_error("Coordinate space W0 is only valid with the xyz coordinate system");
      coord_order -= 1;
      chi_space = FsKind::W0;
      break;
    case CoordSpace::Wchi: chi_space = FsKind::Wchi; break;
    case CoordSpace::Wtheta: chi_space = FsKind::Wtheta; break;
  }
  // With xyz coordinates the two orders are the same. With native ones the
  // third coordinate is height, which is linear in the vertical: order 1 in
  // Wchi, or order 0 in Wtheta (whose dofs sit on the cell's top and bottom).
  const int coord_order_v = xyz ? coord_order : (chi_space == FsKind::Wchi ? 1 : 0);
  const auto chi_fs = spaces.get_fs(meshes.prime, coord_order, coord_order_v, chi_space);
  const char* names[3] = {"chi_1", "chi_2", "chi_3"};
  for (int c = 0; c < 3; ++c) out.chi[c] = Field(chi_fs, names[c]);

  // Port of assign_coordinate_field, computed on the host.
  const int nlayers = chi_fs->nlayers();
  const int ndf = chi_fs->ndf();
  std::vector<r_def> chi_1(chi_fs->undf(), 0.0), chi_2(chi_fs->undf(), 0.0), chi_3(chi_fs->undf(), 0.0);
  std::vector<r_def> panel(pid_fs->undf(), 1.0);
  const int panel_ncells = local_mesh.ncells_global / local_mesh.npanels;
  const bool cubed_sphere = mesh.is_spherical() && mesh.is_topology_periodic();

  r_def inverse_rot[3][3];  // xyz2chi_rot_mat
  kernels::matrix_invert_3x3(out.transform.rot, inverse_rot);
  std::vector<r_def> column_coords;
  for (int cell = 0; cell < chi_fs->ncell(); ++cell) {
    const int pid_dof = pid_fs->dofmap_host(cell, 0);
    if (cubed_sphere)  // calc_panel_id
      panel[pid_dof] = static_cast<r_def>(1 + mesh.gid_from_lid(pid_dof) / panel_ncells);
    mesh.get_column_coords(cell, column_coords);
    if (out.transform.lonlat)
      assign_coordinate_lonlatz(nlayers, ndf, *chi_fs, cell, chi_1, chi_2, chi_3, column_coords,
                                out.transform.to_rotate, inverse_rot, config.planet.scaled_radius);
    else if (xyz || !mesh.is_spherical())
      assign_coordinate_xyz(nlayers, ndf, *chi_fs, cell, mesh.dz(), chi_1, chi_2, chi_3, column_coords,
                            mesh.is_spherical(), config.planet.scaled_radius, !mesh.is_spherical(),
                            local_mesh.domain_max_x, local_mesh.domain_min_y);
    else
      assign_coordinate_alphabetaz(nlayers, ndf, *chi_fs, cell, chi_1, chi_2, chi_3, column_coords,
                                   out.transform.stretch_factor, static_cast<int>(panel[pid_dof]),
                                   config.planet.scaled_radius);
  }
  copy_to_field(chi_1, out.chi[0]);
  copy_to_field(chi_2, out.chi[1]);
  copy_to_field(chi_3, out.chi[2]);
  copy_to_field(panel, out.panel_id);
  // Coordinates are computed on halo cells too, so their halos are up to date.
  for (const Field& chi : out.chi) chi.set_clean(mesh.halo_depth());
  log_event("FEM specifics created");
  return out;
}

}  // namespace lfric
