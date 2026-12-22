#include "infrastructure/global_mesh.hpp"

#include <netcdf.h>

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <unordered_map>

namespace lfric {
namespace {

void check(int status, const std::string& what) {
  if (status != NC_NOERR) throw std::runtime_error("NetCDF error (" + what + "): " + nc_strerror(status));
}

std::string text_attribute(int ncid, int varid, const char* name) {
  std::size_t len = 0;
  check(nc_inq_attlen(ncid, varid, name, &len), name);
  std::string value(len, '\0');
  check(nc_get_att_text(ncid, varid, name, value.data()), name);
  while (!value.empty() && value.back() == '\0') value.pop_back();
  return value;
}

std::size_t dimension(int ncid, const std::string& name) {
  int dimid = 0;
  check(nc_inq_dimid(ncid, name.c_str(), &dimid), name);
  std::size_t len = 0;
  check(nc_inq_dimlen(ncid, dimid, &len), name);
  return len;
}

// Reads an (n, 4) one-based integer connectivity table, returning it zero-based.
std::vector<std::array<int, 4>> read_connectivity(int ncid, const std::string& name, std::size_t n) {
  int varid = 0;
  check(nc_inq_varid(ncid, name.c_str(), &varid), name);
  std::vector<int> flat(n * 4);
  check(nc_get_var_int(ncid, varid, flat.data()), name);
  std::vector<std::array<int, 4>> table(n);
  for (std::size_t i = 0; i < n; ++i)
    for (int j = 0; j < 4; ++j) {
      const int v = flat[i * 4 + j];
      table[i][j] = v > 0 ? v - 1 : -1;  // fill values and zero mean "no neighbour"
    }
  return table;
}

std::vector<double> read_doubles(int ncid, const std::string& name, std::size_t n) {
  int varid = 0;
  check(nc_inq_varid(ncid, name.c_str(), &varid), name);
  std::vector<double> values(n);
  check(nc_get_var_double(ncid, varid, values.data()), name);
  return values;
}

}  // namespace

GlobalMesh GlobalMesh::read_ugrid(const std::string& filename, const std::string& mesh_name) {
  int ncid = 0;
  check(nc_open(filename.c_str(), NC_NOWRITE, &ncid), "open " + filename);

  GlobalMesh m;
  m.name = mesh_name;
  int topo = 0;
  check(nc_inq_varid(ncid, mesh_name.c_str(), &topo), "mesh " + mesh_name);
  m.geometry = text_attribute(ncid, topo, "geometry");
  m.topology = text_attribute(ncid, topo, "topology");
  m.coord_sys = text_attribute(ncid, topo, "coord_sys");
  check(nc_get_att_int(ncid, topo, "npanels", &m.npanels), "npanels");

  // Mesh orientation, stored in degrees. LFRic starts these at its real
  // missing-data value (RMDI) and overwrites them with what the file holds.
  // An older mesh file has no equatorial_latitude, and LFRic then carries
  // RMDI through the degrees-to-radians conversion and uses it. The same is
  // done here so that results match the Fortran on such files.
  constexpr r_def rmdi = -32768.0 * 32768.0;
  r_def pole[2] = {rmdi, rmdi}, island[2] = {rmdi, rmdi}, equator = rmdi;
  if (nc_inq_att(ncid, topo, "north_pole", nullptr, nullptr) == NC_NOERR) check(nc_get_att_double(ncid, topo, "north_pole", pole), "north_pole");
  if (nc_inq_att(ncid, topo, "null_island", nullptr, nullptr) == NC_NOERR) check(nc_get_att_double(ncid, topo, "null_island", island), "null_island");
  if (nc_inq_att(ncid, topo, "equatorial_latitude", nullptr, nullptr) == NC_NOERR) check(nc_get_att_double(ncid, topo, "equatorial_latitude", &equator), "equatorial_latitude");

  m.nverts = static_cast<int>(dimension(ncid, "n" + mesh_name + "_node"));
  m.nedges = static_cast<int>(dimension(ncid, "n" + mesh_name + "_edge"));
  m.ncells = static_cast<int>(dimension(ncid, "n" + mesh_name + "_face"));

  m.vert_on_cell = read_connectivity(ncid, mesh_name + "_face_nodes", m.ncells);
  m.edge_on_cell = read_connectivity(ncid, mesh_name + "_face_edges", m.ncells);
  m.cell_next = read_connectivity(ncid, mesh_name + "_face_links", m.ncells);

  const auto node_x = read_doubles(ncid, mesh_name + "_node_x", m.nverts);
  const auto node_y = read_doubles(ncid, mesh_name + "_node_y", m.nverts);
  const auto face_x = read_doubles(ncid, mesh_name + "_face_x", m.ncells);
  const auto face_y = read_doubles(ncid, mesh_name + "_face_y", m.ncells);

  int node_x_id = 0;
  check(nc_inq_varid(ncid, (mesh_name + "_node_x").c_str(), &node_x_id), "node_x");
  const bool degrees = m.is_coord_sys_ll() && text_attribute(ncid, node_x_id, "units") == "degrees_east";
  const r_def factor = degrees ? degrees_to_radians : 1.0;

  m.vert_coords.resize(m.nverts);
  for (int i = 0; i < m.nverts; ++i) m.vert_coords[i] = {factor * node_x[i], factor * node_y[i]};
  m.cell_coords.resize(m.ncells);
  for (int i = 0; i < m.ncells; ++i) m.cell_coords[i] = {factor * face_x[i], factor * face_y[i]};
  m.north_pole = {factor * pole[0], factor * pole[1]};
  m.null_island = {factor * island[0], factor * island[1]};
  m.equatorial_latitude = factor * equator;
  if (nc_inq_att(ncid, topo, "domain_extents", nullptr, nullptr) == NC_NOERR) {
    const auto ext = read_doubles(ncid, text_attribute(ncid, topo, "domain_extents"), 8);  // (four corners, x y)
    m.domain_max_x = std::max(std::max(ext[0], ext[2]), std::max(ext[4], ext[6]));
    m.domain_min_y = std::min(std::min(ext[1], ext[3]), std::min(ext[5], ext[7]));
    m.domain_min_x = std::min(std::min(ext[0], ext[2]), std::min(ext[4], ext[6]));
    m.domain_max_y = std::max(std::max(ext[1], ext[3]), std::max(ext[5], ext[7]));
  }

  check(nc_close(ncid), "close");

  // calc_cell_on_vertex: cells around each vertex, in the order cells list it.
  m.cell_on_vert.assign(m.nverts, {-1, -1, -1, -1});
  for (int cell = 0; cell < m.ncells; ++cell)
    for (int v = 0; v < 4; ++v) {
      auto& cells = m.cell_on_vert[m.vert_on_cell[cell][v]];
      for (int n = 0; n < 4; ++n) {
        if (cells[n] == cell) break;
        if (cells[n] == -1) {
          cells[n] = cell;
          break;
        }
      }
    }
  m.vert_cell_owner.assign(m.nverts, -1);
  for (int v = 0; v < m.nverts; ++v) m.vert_cell_owner[v] = *std::max_element(m.cell_on_vert[v].begin(), m.cell_on_vert[v].end());
  m.edge_cell_owner.assign(m.nedges, -1);
  for (int cell = 0; cell < m.ncells; ++cell)
    for (int e = 0; e < 4; ++e) m.edge_cell_owner[m.edge_on_cell[cell][e]] = std::max(m.edge_cell_owner[m.edge_on_cell[cell][e]], cell);
  return m;
}

// Port of global_mesh_type%get_cell_id.
GlobalMeshMap GlobalMeshMap::read_ugrid(const std::string& filename, const std::string& source_mesh,
                                        const std::string& target_mesh) {
  int ncid;
  check(nc_open(filename.c_str(), NC_NOWRITE, &ncid), "open " + filename);
  const std::string name = source_mesh + "_" + target_mesh + "_map";
  int varid;
  check(nc_inq_varid(ncid, name.c_str(), &varid), name);
  int dimids[3];
  check(nc_inq_vardimid(ncid, varid, dimids), name);
  std::size_t len[3];
  for (int d = 0; d < 3; ++d) check(nc_inq_dimlen(ncid, dimids[d], &len[d]), name);
  GlobalMeshMap map;  // file dimensions are (source cell, y, x)
  map.ntarget_y = static_cast<int>(len[1]);
  map.ntarget_x = static_cast<int>(len[2]);
  map.target_gid.resize(len[0] * len[1] * len[2]);
  check(nc_get_var_int(ncid, varid, map.target_gid.data()), name);
  for (int& gid : map.target_gid) gid -= 1;  // the file numbers cells from one
  check(nc_close(ncid), "close");
  return map;
}

int GlobalMesh::get_cell_id(int cell, const int x_cells, const int y_cells, const bool check) const {
  constexpr int W = 0, S = 1, E = 2, N = 3;
  const int opposite[4] = {E, N, W, S};
  const int rotate[4] = {S, E, N, W};
  int x_index = x_cells >= 0 ? E : W;
  int y_index = y_cells >= 0 ? N : S;
  const int x_dist = std::abs(x_cells), y_dist = std::abs(y_cells);

  for (int i = 0; i < x_dist; ++i) {
    const int old = cell;
    cell = cell_next[cell][x_index];
    if (cell < 0) throw std::runtime_error("get_cell_id: walked off the mesh");
    if (check && cell_next[cell][opposite[x_index]] != old)
      for (int j = 0; j < 4; ++j)
        if (cell_next[cell][opposite[j]] == old) x_index = j;
  }
  y_index = rotate[x_index];
  if (x_cells < 0) y_index = opposite[y_index];
  if (y_cells < 0) y_index = opposite[y_index];
  for (int i = 0; i < y_dist; ++i) {
    const int old = cell;
    cell = cell_next[cell][y_index];
    if (cell < 0) throw std::runtime_error("get_cell_id: walked off the mesh");
    if (check && cell_next[cell][opposite[y_index]] != old)
      for (int j = 0; j < 4; ++j)
        if (cell_next[cell][opposite[j]] == old) y_index = j;
  }
  return cell;
}

Partition Partition::cubedsphere_serial(const GlobalMesh& global_mesh, int max_stencil_depth) {
  Partition p;
  p.npanels = 6;
  p.num_inner.assign(max_stencil_depth, 0);
  p.num_inner.back() = global_mesh.ncells;
  p.num_edge = 0;
  p.num_halo.assign(max_stencil_depth, 0);
  p.num_ghost = 0;
  p.global_cell_id.resize(global_mesh.ncells);
  for (int i = 0; i < global_mesh.ncells; ++i) p.global_cell_id[i] = i;
  return p;
}

namespace {

// Port of get_auto_partition + xy_decomposition: this rank's rectangle of a
// num_cells_x by num_cells_y panel shared between panel_ranks processes.
// Positions are one-based, as in the Fortran.
void auto_partition(const int relative_rank, const int panel_ranks, const int num_cells_x, const int num_cells_y,
                    int& width, int& height, int& x_pos, int& y_pos, const Partition::Decomposition decomposition,
                    const Partition::Alignment alignment) {
  // (xy_defensive_checks: with maps between meshes every share has the same number of cells)
  const auto check_divisions = [&](const int num_xprocs, const int num_yprocs) {
    if (alignment.constrained && (num_cells_x % num_xprocs != 0 || num_cells_y % num_yprocs != 0))
      throw std::runtime_error("Panel decomposition: " + std::to_string(num_xprocs) + " x " + std::to_string(num_yprocs) +
                               " ranks must divide the panel's " + std::to_string(num_cells_x) + " x " + std::to_string(num_cells_y) + " cells");
  };
  if (decomposition == Partition::Decomposition::row) {  // get_row_partition: every rank takes the full height
    const int num_xprocs = panel_ranks, num_yprocs = 1;
    if (num_cells_x < num_xprocs) throw std::runtime_error("Row decomposition: more ranks than columns of cells");
    check_divisions(num_xprocs, num_yprocs);
    const int xproc = (relative_rank - 1) % num_xprocs;
    const int yproc = (relative_rank - 1) / num_xprocs;
    x_pos = (xproc * num_cells_x) / num_xprocs + 1;
    width = ((xproc + 1) * num_cells_x) / num_xprocs - x_pos + 1;
    y_pos = (yproc * num_cells_y) / num_yprocs + 1;
    height = ((yproc + 1) * num_cells_y) / num_yprocs - y_pos + 1;
    return;
  }
  // The squarest shares of the panel of the coarsest mapped mesh; with maps between the meshes they must also divide it.
  const int mp_cells_x = num_cells_x / alignment.mapping_factor, mp_cells_y = num_cells_y / alignment.mapping_factor;
  const int start_width = static_cast<int>(std::lround(std::sqrt(static_cast<r_def>(mp_cells_x * mp_cells_y / panel_ranks))));
  if (start_width == 0) throw std::runtime_error("Panel decomposition: more ranks than cells of the coarsest mesh's panel");
  const int start_xprocs = mp_cells_x / start_width;
  if (decomposition == Partition::Decomposition::auto_nonuniform) {
    // get_auto_nonuniform_partition: the number of columns must divide the panel's width; nonuniform_decomposition gives each column its
    // share of the ranks, rounded, whose heights are multiples of the mapping factor and differ by no more than that
    int num_xprocs = 0;
    for (int i = 0; i < start_xprocs && num_xprocs == 0; ++i)
      for (const int nx : {start_xprocs - i, start_xprocs + i})
        if (num_xprocs == 0 && (mp_cells_x % nx == 0 || !alignment.constrained)) num_xprocs = nx;
    if (num_xprocs == 0) throw std::runtime_error("Could not automatically partition domain.");
    const int column = ((relative_rank - 1) * num_xprocs) / panel_ranks;
    const r_def avg_rows = static_cast<r_def>(panel_ranks) / static_cast<r_def>(num_xprocs);
    const int row = static_cast<int>(std::fmod(static_cast<r_def>(relative_rank - 1), avg_rows));
    const int rows = static_cast<int>(std::ceil(avg_rows * (column + 1))) - static_cast<int>(std::ceil(avg_rows * column));
    width = num_cells_x / num_xprocs;
    x_pos = 1 + width * column;
    y_pos = 1 + ((row * mp_cells_y) / rows) * alignment.mapping_factor;
    height = (((row + 1) * mp_cells_y) / rows) * alignment.mapping_factor - y_pos + 1;
    return;
  }
  int num_xprocs = 0, num_yprocs = 0;
  const auto fits = [&](const int nx) {
    if (panel_ranks % nx != 0) return false;
    const int ny = panel_ranks / nx;
    if (alignment.constrained && (mp_cells_x % nx != 0 || mp_cells_y % ny != 0)) return false;
    num_xprocs = nx;
    num_yprocs = ny;
    return true;
  };
  for (int i = 0; i < start_xprocs; ++i)
    if (fits(start_xprocs + i) || fits(start_xprocs - i)) break;
  if (num_xprocs <= 0 || num_yprocs <= 0 || num_xprocs * num_yprocs != panel_ranks || num_cells_x < num_xprocs ||
      num_cells_y < num_yprocs)
    throw std::runtime_error("No panel decomposition found for " + std::to_string(panel_ranks) + " ranks per panel" +
                             (alignment.constrained ? " that the coarsest mesh of the run can share" : ""));
  check_divisions(num_xprocs, num_yprocs);
  const int xproc = (relative_rank - 1) % num_xprocs;
  const int yproc = (relative_rank - 1) / num_xprocs;
  x_pos = (xproc * num_cells_x) / num_xprocs + 1;
  width = ((xproc + 1) * num_cells_x) / num_xprocs - x_pos + 1;
  y_pos = (yproc * num_cells_y) / num_yprocs + 1;
  height = ((yproc + 1) * num_cells_y) / num_yprocs - y_pos + 1;
}

}  // namespace

int GlobalMesh::panel_width() const {
  constexpr int W = 0, E = 2;
  if (topology == "periodic" && is_coord_sys_ll() && is_spherical())
    return static_cast<int>(std::lround(std::sqrt(static_cast<float>(ncells / (npanels < 1 ? 6 : npanels)))));
  int west = 0;
  if (topology != "periodic" && topology != "channel")
    while (cell_next[west][W] >= 0) west = cell_next[west][W];
  int width = 1;
  for (int e = cell_next[west][E]; e != west && e >= 0; e = cell_next[e][E]) ++width;
  return width;
}

// Port of partitioner_rectangular_panels for the six-panel cubed sphere.
// The Fortran builds linked lists and then sorts each section by global id;
// since only the sorted sections survive, this builds the sections as sets.
Partition Partition::cubedsphere(const GlobalMesh& g, const int local_rank, const int total_ranks,
                                 const int max_stencil_depth, const bool generate_inner_halos, const Alignment alignment,
                                 const Decomposition decomposition) {
  return rectangular_panels(g, 6, decomposition, local_rank, total_ranks, max_stencil_depth, generate_inner_halos, alignment);
}

Partition Partition::rectangular_panels(const GlobalMesh& g, const int num_panels, const Decomposition decomposition,
                                        const int local_rank, const int total_ranks, const int max_stencil_depth,
                                        const bool generate_inner_halos, const Alignment alignment) {
  constexpr int W = 0, S = 1, E = 2, N = 3;
  const int xproc = 1, yproc = 1;  // the "auto" and "row" decompositions report (1, 1)

  bool cross_panels = false;
  int n_cross_panels = 1;
  int num_cells_x = 0, num_cells_y = 0;
  std::vector<int> face_of_combined_panels;
  std::vector<int> sw_corner_cells;
  if (num_panels == 1) {
    // A planar mesh: the south-west corner cell, walking west and south
    // unless the mesh is periodic that way (when periodic in y, LFRic takes
    // the cell north of cell 1).
    const bool periodic_x = g.topology == "periodic" || g.topology == "channel";
    const bool periodic_y = g.topology == "periodic";
    int cell = 0;
    if (!periodic_x)
      while (g.cell_next[cell][W] >= 0) cell = g.cell_next[cell][W];
    if (!periodic_y) {
      while (g.cell_next[cell][S] >= 0) cell = g.cell_next[cell][S];
    } else {
      cell = g.cell_next[0][N];
    }
    sw_corner_cells.push_back(cell);
    num_cells_x = 1;
    int e = g.cell_next[cell][E];
    while (e != cell && e >= 0) {
      ++num_cells_x;
      e = g.cell_next[e][E];
    }
    num_cells_y = g.ncells / num_cells_x;
  }
  if (num_panels != 1) {
    const int ncell = static_cast<int>(std::lround(std::sqrt(static_cast<r_def>(g.ncells) / static_cast<r_def>(num_panels))));
    if (xproc * yproc * 2 == total_ranks && total_ranks % 2 == 0) {
      cross_panels = true;  // two ranks: three panels each
      n_cross_panels = 2;
      num_cells_x = ncell * 3;
      num_cells_y = ncell;
      face_of_combined_panels = {3, 5};
    } else if (xproc * yproc * 3 == total_ranks && total_ranks % 3 == 0) {
      cross_panels = true;  // three ranks: two panels each
      n_cross_panels = 3;
      num_cells_x = ncell * 2;
      num_cells_y = ncell;
      face_of_combined_panels = {3, 4, 5};
    } else if (total_ranks % num_panels == 0) {
      num_cells_x = num_cells_y = ncell;
    } else {
      throw std::runtime_error("Cubed-sphere partitioning needs 2, 3 or a multiple of 6 ranks");
    }

    // The south-west corner cell of each panel: at each corner of the cube,
    // the cell whose north and east neighbours are not the other two cells there.
    for (int v = 0; v < g.nverts; ++v) {
      const auto& cells = g.cell_on_vert[v];
      if (cells[3] != -1) continue;
      for (int j = 0; j < 3; ++j) {
        const auto& next = g.cell_next[cells[j]];
        const int oth1 = cells[(j + 1) % 3], oth2 = cells[(j + 2) % 3];
        if (next[N] != oth1 && next[N] != oth2 && next[E] != oth1 && next[E] != oth2) sw_corner_cells.push_back(cells[j]);
      }
    }
  }
  if (static_cast<int>(sw_corner_cells.size()) != num_panels)
    throw std::runtime_error("Expected to find six cubed-sphere panels");

  const int groups = cross_panels ? n_cross_panels : num_panels;
  const int face = (groups * local_rank) / total_ranks + 1;  // one-based
  const int panel_ranks = total_ranks / groups;
  const int relative_rank = local_rank - panel_ranks * (face - 1) + 1;

  int num_x, num_y, start_x, start_y;
  auto_partition(relative_rank, panel_ranks, num_cells_x, num_cells_y, num_x, num_y, start_x, start_y,
                 decomposition, alignment);

  int start1 = start_x, end1 = start_x + num_x - 1;
  int start2 = start_y, end2 = start_y + num_y - 1, inc2 = 1;
  int start_cell;
  if (cross_panels) {
    start_cell = sw_corner_cells[face_of_combined_panels[face - 1] - 1];
    if (n_cross_panels == 2 && start_cell == sw_corner_cells[4]) {
      start_cell = g.get_cell_id(start_cell, 0, num_cells_y - 1);
      num_y = num_cells_x / xproc;
      num_x = num_cells_y / yproc;
      start1 = start_y;
      end1 = start1 + num_x - 1;
      start2 = -start_x + 2;
      end2 = start2 - num_y + 1;
      inc2 = -1;
    }
  } else {
    start_cell = sw_corner_cells[face - 1];
  }

  // Owned cells, and those of them on the rim of the rectangle ("edge" cells).
  std::set<int> owned, edge;
  for (int iy = start2; inc2 > 0 ? iy <= end2 : iy >= end2; iy += inc2)
    for (int ix = start1; ix <= end1; ++ix) {
      const int cell = g.get_cell_id(start_cell, ix - 1, iy - 1, cross_panels);
      owned.insert(cell);
      if (ix == start1 || ix == end1 || iy == start2 || iy == end2) edge.insert(cell);
    }

  // apply_stencil: cells sharing a vertex with `from` that are not yet known.
  std::set<int> known = edge;
  auto ring_around = [&](const std::set<int>& from, const bool exclude_owned) {
    std::set<int> ring;
    for (int cell : from)
      for (int v = 0; v < 4; ++v)
        for (int other : g.cell_on_vert[g.vert_on_cell[cell][v]])
          if (other >= 0 && !known.count(other) && !(exclude_owned && owned.count(other))) ring.insert(other);
    known.insert(ring.begin(), ring.end());
    return ring;
  };

  // Halo rings outwards, then one ring of ghost cells.
  std::vector<std::set<int>> halo(max_stencil_depth);
  std::set<int> previous = edge;
  for (int depth = 0; depth < max_stencil_depth; ++depth) {
    halo[depth] = ring_around(previous, true);
    if (!halo[depth].empty()) previous = halo[depth];
  }
  const std::set<int> ghost = ring_around(previous, true);

  // Inner rings inwards from the edge cells; everything left is the deepest.
  std::vector<std::set<int>> inner(max_stencil_depth);
  if (generate_inner_halos) {
    previous = edge;
    for (int depth = 0; depth < max_stencil_depth - 1; ++depth) {
      inner[depth] = ring_around(previous, false);
      previous = inner[depth];
    }
  }
  for (int cell : owned)
    if (!known.count(cell)) inner[max_stencil_depth - 1].insert(cell);

  Partition p;
  p.npanels = num_panels;
  p.num_inner.resize(max_stencil_depth);
  p.num_halo.resize(max_stencil_depth);
  auto append = [&](const std::set<int>& cells) { p.global_cell_id.insert(p.global_cell_id.end(), cells.begin(), cells.end()); };
  for (int depth = max_stencil_depth; depth >= 1; --depth) {
    p.num_inner[depth - 1] = static_cast<int>(inner[depth - 1].size());
    append(inner[depth - 1]);
  }
  p.num_edge = static_cast<int>(edge.size());
  append(edge);
  for (int depth = 1; depth <= max_stencil_depth; ++depth) {
    p.num_halo[depth - 1] = static_cast<int>(halo[depth - 1].size());
    append(halo[depth - 1]);
  }
  p.num_ghost = static_cast<int>(ghost.size());
  append(ghost);
  return p;
}

// Port of local_mesh_type%initialise_full.
LocalMesh::LocalMesh(const GlobalMesh& g, const Partition& partition, const std::vector<int>& owner_of_global_cell)
    : name(g.name),
      north_pole(g.north_pole),
      null_island(g.null_island),
      equatorial_latitude(g.equatorial_latitude),
      domain_max_x(g.domain_max_x),
      domain_min_y(g.domain_min_y),
      domain_min_x(g.domain_min_x),
      domain_max_y(g.domain_max_y),
      spherical(g.is_spherical()),
      ll_coords(g.is_coord_sys_ll()),
      topology_periodic(g.topology == "periodic"),
      npanels(g.npanels),
      ncells_global(g.ncells),
      num_ghost(partition.num_ghost),
      num_inner(partition.num_inner),
      num_halo(partition.num_halo),
      num_edge(partition.num_edge),
      gid_from_lid(partition.global_cell_id) {
  const int n = static_cast<int>(gid_from_lid.size());
  ncells = n - num_ghost;

  lid_from_gid_.assign(g.ncells, -1);
  for (int lid = 0; lid < n; ++lid) lid_from_gid_[gid_from_lid[lid]] = lid;

  cell_next.resize(n);
  vert_on_cell.resize(n);
  edge_on_cell.resize(n);
  cell_owner.resize(n);
  std::unordered_map<int, int> vert_lid, edge_lid;
  for (int lid = 0; lid < n; ++lid) {
    const int gid = gid_from_lid[lid];
    cell_owner[lid] = owner_of_global_cell[gid];
    for (int j = 0; j < 4; ++j) {
      cell_next[lid][j] = lid_from_gid(g.cell_next[gid][j]);
      // Vertices and edges are numbered locally in order of first appearance.
      const int vg = g.vert_on_cell[gid][j];
      auto v = vert_lid.find(vg);
      if (v == vert_lid.end()) {
        v = vert_lid.emplace(vg, static_cast<int>(vert_gid.size())).first;
        vert_gid.push_back(vg);
      }
      vert_on_cell[lid][j] = v->second;
    }
  }
  for (int lid = 0; lid < n; ++lid) {
    const int gid = gid_from_lid[lid];
    for (int j = 0; j < 4; ++j) {
      const int eg = g.edge_on_cell[gid][j];
      auto e = edge_lid.find(eg);
      if (e == edge_lid.end()) {
        e = edge_lid.emplace(eg, static_cast<int>(edge_gid.size())).first;
        edge_gid.push_back(eg);
      }
      edge_on_cell[lid][j] = e->second;
    }
  }
  nverts = static_cast<int>(vert_gid.size());
  nedges = static_cast<int>(edge_gid.size());

  vert_coords.resize(nverts);
  vert_cell_owner.resize(nverts);
  for (int v = 0; v < nverts; ++v) {
    vert_coords[v] = g.vert_coords[vert_gid[v]];
    vert_cell_owner[v] = lid_from_gid(g.vert_cell_owner[vert_gid[v]]);
  }
  edge_cell_owner.resize(nedges);
  for (int e = 0; e < nedges; ++e) edge_cell_owner[e] = lid_from_gid(g.edge_cell_owner[edge_gid[e]]);
}

LocalMesh LocalMesh::read_partitioned(const std::string& filename, const std::string& mesh_name) {
  int ncid = 0;
  check(nc_open(filename.c_str(), NC_NOWRITE, &ncid), "open " + filename);
  LocalMesh m;
  m.name = mesh_name;
  int topo = 0;
  check(nc_inq_varid(ncid, mesh_name.c_str(), &topo), "mesh " + mesh_name);
  const std::string geometry = text_attribute(ncid, topo, "geometry");
  const std::string coord_sys = text_attribute(ncid, topo, "coord_sys");
  m.spherical = geometry == "spherical";
  m.ll_coords = coord_sys == "ll";
  m.topology_periodic = text_attribute(ncid, topo, "topology") == "periodic";
  constexpr r_def rmdi = -32768.0 * 32768.0;
  r_def pole[2] = {rmdi, rmdi}, island[2] = {rmdi, rmdi}, equator = rmdi;
  if (nc_inq_att(ncid, topo, "north_pole", nullptr, nullptr) == NC_NOERR) check(nc_get_att_double(ncid, topo, "north_pole", pole), "north_pole");
  if (nc_inq_att(ncid, topo, "null_island", nullptr, nullptr) == NC_NOERR) check(nc_get_att_double(ncid, topo, "null_island", island), "null_island");
  if (nc_inq_att(ncid, topo, "equatorial_latitude", nullptr, nullptr) == NC_NOERR) check(nc_get_att_double(ncid, topo, "equatorial_latitude", &equator), "equatorial_latitude");

  int global_info = 0, partition_info = 0;
  check(nc_inq_varid(ncid, (mesh_name + "_global").c_str(), &global_info), "global info");
  check(nc_inq_varid(ncid, (mesh_name + "_partition").c_str(), &partition_info), "partition info");
  check(nc_get_att_int(ncid, global_info, "npanels", &m.npanels), "npanels");
  check(nc_get_att_int(ncid, global_info, "ncells", &m.ncells_global), "ncells");
  int inner_depth = 0, halo_depth = 0;
  check(nc_get_att_int(ncid, partition_info, "inner_depth", &inner_depth), "inner_depth");
  check(nc_get_att_int(ncid, partition_info, "halo_depth", &halo_depth), "halo_depth");
  check(nc_get_att_int(ncid, partition_info, "n_edge_cells", &m.num_edge), "n_edge_cells");
  check(nc_get_att_int(ncid, partition_info, "n_ghost_cells", &m.num_ghost), "n_ghost_cells");
  const auto read_ints = [&](const std::string& name, const std::size_t n) {
    int varid = 0;
    check(nc_inq_varid(ncid, name.c_str(), &varid), name);
    std::vector<int> v(n);
    check(nc_get_var_int(ncid, varid, v.data()), name);
    return v;
  };
  m.num_inner = read_ints(mesh_name + "_num_inner", inner_depth);
  m.num_halo = read_ints(mesh_name + "_num_halo", halo_depth);

  const int nverts = static_cast<int>(dimension(ncid, "n" + mesh_name + "_node"));
  const int nedges = static_cast<int>(dimension(ncid, "n" + mesh_name + "_edge"));
  const int n = static_cast<int>(dimension(ncid, "n" + mesh_name + "_face"));
  m.ncells = n - m.num_ghost;
  m.nverts = nverts;
  m.nedges = nedges;
  m.vert_on_cell = read_connectivity(ncid, mesh_name + "_face_nodes", n);
  m.edge_on_cell = read_connectivity(ncid, mesh_name + "_face_edges", n);
  m.cell_next = read_connectivity(ncid, mesh_name + "_face_links", n);
  const auto gids = read_ints(mesh_name + "_cell_gids", n);
  m.gid_from_lid.resize(n);
  for (int i = 0; i < n; ++i) m.gid_from_lid[i] = gids[i] - 1;
  const auto node_gids = read_connectivity(ncid, mesh_name + "_node_gids_on_cell", n);
  const auto edge_gids = read_connectivity(ncid, mesh_name + "_edge_gids_on_cell", n);
  m.vert_gid.assign(nverts, -1);
  m.edge_gid.assign(nedges, -1);
  for (int c = 0; c < n; ++c)
    for (int j = 0; j < 4; ++j) {
      if (m.vert_on_cell[c][j] >= 0) m.vert_gid[m.vert_on_cell[c][j]] = node_gids[c][j];
      if (m.edge_on_cell[c][j] >= 0) m.edge_gid[m.edge_on_cell[c][j]] = edge_gids[c][j];
    }
  const auto to_local = [](std::vector<int> v) {
    for (int& x : v) x = x > 0 ? x - 1 : -1;
    return v;
  };
  m.vert_cell_owner = to_local(read_ints(mesh_name + "_node_cell_owner", nverts));
  m.edge_cell_owner = to_local(read_ints(mesh_name + "_edge_cell_owner", nedges));

  const auto node_x = read_doubles(ncid, mesh_name + "_node_x", nverts);
  const auto node_y = read_doubles(ncid, mesh_name + "_node_y", nverts);
  int node_x_id = 0;
  check(nc_inq_varid(ncid, (mesh_name + "_node_x").c_str(), &node_x_id), "node_x");
  const bool degrees = m.ll_coords && text_attribute(ncid, node_x_id, "units") == "degrees_east";
  const r_def factor = degrees ? degrees_to_radians : 1.0;
  m.vert_coords.resize(nverts);
  for (int i = 0; i < nverts; ++i) m.vert_coords[i] = {factor * node_x[i], factor * node_y[i]};
  m.north_pole = {factor * pole[0], factor * pole[1]};
  m.null_island = {factor * island[0], factor * island[1]};
  m.equatorial_latitude = factor * equator;
  int ext_id = 0;
  if (nc_inq_varid(ncid, (mesh_name + "_domain_extents").c_str(), &ext_id) == NC_NOERR) {
    const auto ext = read_doubles(ncid, mesh_name + "_domain_extents", 8);
    m.domain_max_x = std::max(std::max(ext[0], ext[2]), std::max(ext[4], ext[6]));
    m.domain_min_y = std::min(std::min(ext[1], ext[3]), std::min(ext[5], ext[7]));
    m.domain_min_x = std::min(std::min(ext[0], ext[2]), std::min(ext[4], ext[6]));
    m.domain_max_y = std::max(std::max(ext[1], ext[3]), std::max(ext[5], ext[7]));
  }
  check(nc_close(ncid), "close");

  m.lid_from_gid_.assign(m.ncells_global, -1);
  for (int lid = 0; lid < n; ++lid) m.lid_from_gid_[m.gid_from_lid[lid]] = lid;
  return m;
}

void LocalMesh::set_cell_owners(const std::vector<int>& owner_of_global_cell) {
  cell_owner.resize(gid_from_lid.size());
  for (std::size_t lid = 0; lid < gid_from_lid.size(); ++lid) cell_owner[lid] = owner_of_global_cell[gid_from_lid[lid]];
}

std::vector<int> LocalMesh::read_partitioned_map(const std::string& filename, const std::string& source,
                                                 const std::string& target, const int ncells_source, int& nx, int& ny) {
  int ncid = 0;
  check(nc_open(filename.c_str(), NC_NOWRITE, &ncid), "open " + filename);
  nx = static_cast<int>(dimension(ncid, "n" + target + "_cells_per_" + source + "_x"));
  ny = static_cast<int>(dimension(ncid, "n" + target + "_cells_per_" + source + "_y"));
  const int nmap = static_cast<int>(dimension(ncid, "n" + source + "_map_face"));
  const std::string name = source + "_" + target + "_map";
  int varid = 0;
  check(nc_inq_varid(ncid, name.c_str(), &varid), name);
  std::vector<int> flat(static_cast<std::size_t>(nmap) * nx * ny);
  check(nc_get_var_int(ncid, varid, flat.data()), name);
  check(nc_close(ncid), "close");
  std::vector<int> out(static_cast<std::size_t>(ncells_source) * nx * ny, -1);
  for (int c = 0; c < nmap && c < ncells_source; ++c)
    for (int i = 0; i < nx * ny; ++i) {
      const int v = flat[static_cast<std::size_t>(c) * nx * ny + i];
      out[static_cast<std::size_t>(c) * nx * ny + i] = v > 0 ? v - 1 : -1;
    }
  return out;
}

int LocalMesh::lid_from_gid(const int gid) const { return gid >= 0 ? lid_from_gid_[gid] : -1; }

int LocalMesh::last_inner_cell(int depth) const {
  int last = 0;
  for (int i = inner_depth(); i >= depth; --i) last += num_inner[i - 1];
  return last;
}

int LocalMesh::last_edge_cell() const { return last_inner_cell(1) + num_edge; }

int LocalMesh::last_halo_cell(int depth) const {
  int last = last_edge_cell();
  for (int i = 1; i <= depth; ++i) last += num_halo[i - 1];
  return last;
}

}  // namespace lfric
