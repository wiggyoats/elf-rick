// The XIOS backend of lfric::io::Output: ports of LFRic's lfric_xios
// component (lfric_xios_driver_mod, lfric_xios_context_mod,
// lfric_xios_setup_mod, lfric_xios_file_mod's diagnostic-file registration
// and lfric_xios_write_mod's write_field_generic), calling XIOS through its
// C interface. The XML (iodef.xml and the files it includes) is LFRic's own,
// so the files, fields and grids are defined exactly as for the Fortran.
#include <exception>
#include "components/lfric-xios/output.hpp"

#include <Kokkos_Core.hpp>
#include <netcdf.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/constants.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "components/lfric-xios/xios_api.hpp"
#include "components/science/coordinates.hpp"
#include "components/science/coordinates.hpp"

namespace lfric::io {

bool have_xios() { return true; }

namespace {

using namespace lfric::xios;

int len(const std::string& s) { return static_cast<int>(s.size()); }

// function_space%get_levels for lowest-order spaces: the vertical position
// (in layers) of each level of dofs.
std::vector<double> levels_of(const FunctionSpace& fs) {
  std::vector<double> levels;
  const int nlayers = fs.nlayers();
  switch (fs.kind()) {
    case FsKind::W0:
    case FsKind::Wtheta:
    case FsKind::W2V:
      for (int k = 0; k <= nlayers; ++k) levels.push_back(k);
      break;
    case FsKind::W3:
    case FsKind::W2H:
      for (int k = 0; k < nlayers; ++k) levels.push_back(k + 0.5);
      break;
    default:
      throw std::runtime_error("io: output of this function space is not ported");
  }
  return levels;
}

cxios_date parse_date(const std::string& s) {  // parse_date_as_xios: "YYYY-MM-DD hh:mm:ss"
  cxios_date d{};
  if (std::sscanf(s.c_str(), "%d-%d-%d %d:%d:%d", &d.year, &d.month, &d.day, &d.hour, &d.minute, &d.second) != 6)
    throw std::runtime_error("io: cannot read the date '" + s + "'");
  return d;
}

// A date plus a number of seconds (the Gregorian calendar).
cxios_date add_seconds(const cxios_date& d, const double secs) {
  std::tm t{};
  t.tm_year = d.year - 1900;
  t.tm_mon = d.month - 1;
  t.tm_mday = d.day;
  t.tm_hour = d.hour;
  t.tm_min = d.minute;
  t.tm_sec = d.second;
  const std::time_t base = timegm(&t) + static_cast<std::time_t>(secs);
  std::tm r{};
  gmtime_r(&base, &r);
  return {r.tm_year + 1900, r.tm_mon + 1, r.tm_mday, r.tm_hour, r.tm_min, r.tm_sec};
}

cxios_duration seconds(const double s) {
  cxios_duration d{};
  d.second = s;
  return d;
}

// Host copy of a field's values.
std::vector<r_def> host_values(const Field& f) {
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  return std::vector<r_def>(h.data(), h.data() + h.extent(0));
}

void to_device(const Field& f, const std::vector<r_def>& v) {
  auto h = Kokkos::create_mirror_view(f.data());
  for (std::size_t i = 0; i < v.size(); ++i) h(i) = v[i];
  Kokkos::deep_copy(f.data(), h);
}

// chi2xyz for the coordinate systems the port supports (coords::chi2xyz; output on stretched meshes is not ported).
void chi2xyz_checked(const coords::ChiTransform& t, const r_def c1, const r_def c2, const r_def c3, const int panel,
                     r_def& x, r_def& y, r_def& z) {
  if (t.to_stretch) throw std::runtime_error("io: output on stretched meshes is not ported");
  coords::chi2xyz(t, c1, c2, c3, panel, x, y, z);
}

struct Coords3 {
  std::array<std::vector<r_def>, 3> v;
};

// Port of nodal_xyz_coordinates_code: the Cartesian position of each W0
// node (written cell by cell up to the last edge cell, as the PSy layer does).
Coords3 sample_chi_xyz(const Coordinates& c, const FunctionSpace& w0) {
  const FunctionSpace& wx = c.chi[0].fs();
  std::vector<std::array<r_def, 3>> nodes(w0.ndf());
  for (int df = 0; df < w0.ndf(); ++df) nodes[df] = w0.nodal_coords(df);
  const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(nodes, false));
  const std::array<std::vector<r_def>, 3> chi = {host_values(c.chi[0]), host_values(c.chi[1]), host_values(c.chi[2])};
  const std::vector<r_def> pid = host_values(c.panel_id);
  Coords3 out;
  for (auto& v : out.v) v.assign(w0.undf(), 0.0);
  const int nlayers = w0.nlayers();
  for (int cell = 0; cell < w0.mesh().last_edge_cell(); ++cell) {
    const int ipanel = static_cast<int>(pid[c.panel_id.fs().dofmap_host(cell, 0)]);
    for (int k = 0; k < nlayers; ++k)
      for (int dfx = 0; dfx < w0.ndf(); ++dfx) {
        r_def p[3] = {0.0, 0.0, 0.0};
        for (int dfc = 0; dfc < wx.ndf(); ++dfc) {
          const int i = wx.dofmap_host(cell, dfc) + k;
          for (int d = 0; d < 3; ++d) p[d] = p[d] + chi[d][i] * basis(0, dfc, dfx);
        }
        const int j = w0.dofmap_host(cell, dfx) + k;
        chi2xyz_checked(c.transform, p[0], p[1], p[2], ipanel, out.v[0][j], out.v[1][j], out.v[2][j]);
      }
  }
  return out;
}

// Port of nodal_coordinates_code (cells up to the first halo row) followed by
// pointwise_convert_xyz2llr (dofs up to the last annexed one): longitude,
// latitude and radius at the nodes of `fs`, from the W0 positions.
Coords3 nodal_llr(const FunctionSpace& fs, const FunctionSpace& w0, const Coords3& sample) {
  std::vector<std::array<r_def, 3>> nodes(fs.ndf());
  for (int df = 0; df < fs.ndf(); ++df) nodes[df] = fs.nodal_coords(df);
  const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w0.basis_at(nodes, false));
  Coords3 out;
  for (auto& v : out.v) v.assign(fs.undf(), 0.0);
  const int nlayers = fs.nlayers();
  for (int cell = 0; cell < fs.mesh().last_halo_cell(1); ++cell)
    for (int k = 0; k < nlayers; ++k)
      for (int dfx = 0; dfx < fs.ndf(); ++dfx) {
        r_def p[3] = {0.0, 0.0, 0.0};
        for (int dfc = 0; dfc < w0.ndf(); ++dfc) {
          const int i = w0.dofmap_host(cell, dfc) + k;
          for (int d = 0; d < 3; ++d) p[d] = p[d] + sample.v[d][i] * basis(0, dfc, dfx);
        }
        const int j = fs.dofmap_host(cell, dfx) + k;
        for (int d = 0; d < 3; ++d) out.v[d][j] = p[d];
      }
  if (fs.mesh().is_spherical())
    for (int df = 0; df < fs.last_dof_annexed(); ++df) {
      r_def lon, lat, r;
      coords::xyz2llr(out.v[0][df], out.v[1][df], out.v[2][df], lon, lat, r);
      out.v[0][df] = lon;
      out.v[1][df] = lat;
      out.v[2][df] = r;
    }
  return out;
}

int exclusive_prefix_sum(const int local) {
  std::vector<int> all(parallel::size());
  MPI_Allgather(&local, 1, MPI_INT, all.data(), 1, MPI_INT, parallel::comm());
  int before = 0;
  for (int r = 0; r < parallel::rank(); ++r) before += all[r];
  return before;
}

int global_sum(const int local) {
  int total = 0;
  MPI_Allreduce(&local, &total, 1, MPI_INT, MPI_SUM, parallel::comm());
  return total;
}

// lfric_xios_process_output_mod: XIOS takes no projected coordinates, so those of a planar mesh are given to it scaled down, to pass for
// degrees, and the files say so once they are closed (fix_planar_coordinates).
constexpr double xyz_scaling_factor = 1.0e-4;

// Port of init_xios_domain. On a planar mesh the bounds are changed for the caller too (the Fortran's inout arrays): the second domain made
// with them has them scaled twice.
void init_ugrid_domain(const std::string& id, const FunctionSpace& fs, const FunctionSpace& w0, const Coords3& sample,
                       std::vector<double>& bounds_lon, std::vector<double>& bounds_lat, const std::string& mesh_name,
                       const int nverts, std::vector<int> index) {
  const r_def r2d = fs.mesh().is_spherical() ? radians_to_degrees : 1.0;
  const Coords3 llr = nodal_llr(fs, w0, sample);
  const int n_levels = static_cast<int>(levels_of(fs).size());
  const int local_size = fs.last_dof_owned() / n_levels;
  std::vector<double> lat(local_size), lon(local_size);
  for (int i = 0; i < local_size; ++i) {
    lat[i] = llr.v[1][static_cast<std::size_t>(i) * n_levels] * r2d;
    lon[i] = llr.v[0][static_cast<std::size_t>(i) * n_levels] * r2d;
  }
  if (!fs.mesh().is_spherical()) {
    const LocalMesh& lm = fs.mesh().local_mesh();
    if (lm.topology_periodic) {
      // the domain's edges on a biperiodic mesh: its west and south edges are written as the east and north ones
      const auto wrap = [](double& x, const r_def lowest, const r_def highest) {
        if (std::abs(x - lowest) < 1.0e-8) x = highest;
      };
      for (int i = 0; i < local_size; ++i) {
        wrap(lon[i], lm.domain_min_x, lm.domain_max_x);
        wrap(lat[i], lm.domain_min_y, lm.domain_max_y);
        for (int j = 0; j < nverts; ++j) {
          wrap(bounds_lon[static_cast<std::size_t>(i) * nverts + j], lm.domain_min_x, lm.domain_max_x);
          wrap(bounds_lat[static_cast<std::size_t>(i) * nverts + j], lm.domain_min_y, lm.domain_max_y);
        }
      }
    }
    for (std::vector<double>* v : {&lat, &lon, &bounds_lat, &bounds_lon})
      for (double& x : *v) x = x * xyz_scaling_factor;
  }
  const int ibegin = exclusive_prefix_sum(local_size), ni_glo = global_sum(local_size);

  Ptr group, domain;
  cxios_domaingroup_handle_create(&group, "domain_definition", len("domain_definition"));
  bool valid = false;
  cxios_domain_valid_id(&valid, id.c_str(), len(id));
  if (valid) {
    log_event("XIOS domain ['" + id + "'] is already registered.");
    cxios_domain_handle_create(&domain, id.c_str(), len(id));
  } else {
    cxios_xml_tree_add_domain(group, &domain, id.c_str(), len(id));
  }
  cxios_set_domain_ni_glo(domain, ni_glo);
  cxios_set_domain_ibegin(domain, ibegin);
  cxios_set_domain_ni(domain, local_size);
  cxios_set_domain_type(domain, "unstructured", len("unstructured"));
  cxios_set_domain_nvertex(domain, nverts);
  int extent1[1] = {local_size};
  cxios_set_domain_lonvalue_1d(domain, lon.data(), extent1);
  cxios_set_domain_latvalue_1d(domain, lat.data(), extent1);
  int extent2[2] = {nverts, local_size};
  cxios_set_domain_bounds_lon_1d(domain, bounds_lon.data(), extent2);
  cxios_set_domain_bounds_lat_1d(domain, bounds_lat.data(), extent2);
  cxios_set_domain_name(domain, mesh_name.c_str(), len(mesh_name));
  cxios_set_domain_dim_i_name(domain, mesh_name.c_str(), len(mesh_name));
  index.resize(local_size);
  cxios_set_domain_i_index(domain, index.data(), extent1);
}

// Port of legacy_domain_init for a lowest-order space: every dof of the space, level and all, is a point of one horizontal domain. The spaces
// of `use_i_index` give their global dof ids (W2's are left to XIOS). No coordinate is scaled or wrapped here.
void init_legacy_domain(const std::string& id, const FunctionSpace& fs, const FunctionSpace& w0, const Coords3& sample, const bool use_index) {
  const r_def r2d = fs.mesh().is_spherical() ? radians_to_degrees : 1.0;
  const Coords3 llr = nodal_llr(fs, w0, sample);
  const int n = fs.last_dof_owned();
  std::vector<double> lon(n), lat(n);
  for (int i = 0; i < n; ++i) {
    lon[i] = llr.v[0][i] * r2d;
    lat[i] = llr.v[1][i] * r2d;
  }
  const int ibegin = exclusive_prefix_sum(n), ni_glo = global_sum(n);
  Ptr group, domain;
  cxios_domaingroup_handle_create(&group, "domain_definition", len("domain_definition"));
  cxios_xml_tree_add_domain(group, &domain, id.c_str(), len(id));
  cxios_set_domain_ni_glo(domain, ni_glo);
  cxios_set_domain_ibegin(domain, ibegin);
  cxios_set_domain_ni(domain, n);
  cxios_set_domain_type(domain, "unstructured", len("unstructured"));
  cxios_set_domain_nvertex(domain, 1);
  int extent1[1] = {n}, extent2[2] = {1, n};
  cxios_set_domain_lonvalue_1d(domain, lon.data(), extent1);
  cxios_set_domain_latvalue_1d(domain, lat.data(), extent1);
  cxios_set_domain_bounds_lon_1d(domain, lon.data(), extent2);
  cxios_set_domain_bounds_lat_1d(domain, lat.data(), extent2);
  if (use_index) {
    std::vector<int> index(n);
    for (int i = 0; i < n; ++i) index[i] = static_cast<int>(fs.global_dof_id()[i]);
    cxios_set_domain_i_index(domain, index.data(), extent1);
  }
}

// Port of init_xios_axis.
void init_axis(const std::string& id, const FunctionSpace& fs) {
  std::vector<double> levels = levels_of(fs);
  Ptr group, axis;
  cxios_axisgroup_handle_create(&group, "axis_definition", len("axis_definition"));
  cxios_xml_tree_add_axis(group, &axis, id.c_str(), len(id));
  cxios_set_axis_n_glo(axis, static_cast<int>(levels.size()));
  int extent[1] = {static_cast<int>(levels.size())};
  cxios_set_axis_value(axis, levels.data(), extent);
}

// Port of init_xios_mesh for the prime mesh: the UGRID node, edge and face
// domains, their cell bounds from calc_xios_domain_coords, and their global
// indices (get_global_{vert,edge,cell}_dof_id_2d), and the same three as CF domains (node_cf, edge_cf, face_cf: the
// checkpoint files', which name the mesh by their own id).
//
// A mesh that is not the prime mesh (init_xios_mesh with prime_mesh false: the meshes of the multires coupling, which a file on
// a coarser mesh, such as the coarse nudging file's, is read on) has its domains named after the mesh, `<mesh_name>_node`,
// `<mesh_name>_edge`, `<mesh_name>_face` and the _cf ones, naming the mesh as their UGRID mesh; no axes and no legacy domains.
void init_mesh_domains(const Meshes& meshes, FunctionSpaceCollection& spaces, const Coordinates& coordinates,
                       const std::string& mesh_name = "") {
  const auto w0p = spaces.get_fs(meshes.prime, 0, 0, FsKind::W0);
  const auto w2hp = spaces.get_fs(meshes.prime, 0, 0, FsKind::W2H);
  const auto w3p = spaces.get_fs(meshes.prime, 0, 0, FsKind::W3);
  const auto w2h_2d = spaces.get_fs(meshes.twod, 0, 0, FsKind::W2H);
  const FunctionSpace &w0 = *w0p, &w2h = *w2hp, &w3 = *w3p;
  const Mesh& mesh = *meshes.prime;
  const LocalMesh& lm = mesh.local_mesh();
  const int nlayers = mesh.nlayers(), nfull = nlayers + 1;
  const r_def r2d = mesh.is_spherical() ? radians_to_degrees : 1.0;
  // (init_xios_mesh then takes the coordinates as they are, without the W0 sampling)
  if (!mesh.is_spherical() && coordinates.chi[0].fs().kind() != FsKind::Wtheta)
    throw std::runtime_error("io: output on planar meshes is ported for coord_space 'Wtheta' only");

  // sample_chi, with its first halo row filled.
  Coords3 sample = sample_chi_xyz(coordinates, w0);
  for (int d = 0; d < 3; ++d) {
    const Field f(w0p, "sample_chi");
    to_device(f, sample.v[d]);
    f.halo_exchange(1);
    sample.v[d] = host_values(f);
  }

  // calc_xios_domain_coords
  const int ncells = mesh.last_edge_cell();
  const int owned_nodes = w0.last_dof_owned() / nfull, annexed_nodes = w0.last_dof_annexed() / nfull;
  const int last_owned_edge = w2h_2d->last_dof_owned() / static_cast<int>(levels_of(*w2h_2d).size());
  std::vector<double> node_lon(annexed_nodes), node_lat(annexed_nodes);
  std::vector<double> face_lon(4 * ncells), face_lat(4 * ncells);
  std::vector<double> edge_lon, edge_lat;
  std::vector<int> processed;
  std::vector<std::array<r_def, 3>> w0_nodes(w0.ndf());
  for (int df = 0; df < w0.ndf(); ++df) w0_nodes[df] = w0.nodal_coords(df);
  const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w0.basis_at(w0_nodes, false));
  for (int cell = 0; cell < ncells; ++cell) {
    for (int dfx = 0; dfx < w0.ndf() / 2; ++dfx) {
      // sample_chi at the cell's bottom vertices (W0 basis at W0 nodes)
      r_def xyz[3] = {0.0, 0.0, 0.0};
      for (int dfc = 0; dfc < w0.ndf() / 2; ++dfc)
        for (int d = 0; d < 3; ++d) xyz[d] = xyz[d] + sample.v[d][w0.dofmap_host(cell, dfc)] * b(0, dfc, dfx);
      r_def lon = xyz[0], lat = xyz[1], r = xyz[2];  // (a planar mesh: x and y)
      if (mesh.is_spherical()) coords::xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, r);
      const int node_index = w0.dofmap_host(cell, dfx) / nfull;
      node_lon[node_index] = lon * r2d;
      node_lat[node_index] = lat * r2d;
      face_lon[4 * cell + dfx] = lon * r2d;
      face_lat[4 * cell + dfx] = lat * r2d;
    }
    for (int e = 0; e < 4; ++e) {
      const int v1 = e == 0 ? 3 : e - 1, v2 = e;
      const int dof = w2h_2d->dofmap_host(cell, e);
      bool seen = false;
      for (const int p : processed) seen = seen || p == dof;
      if (!seen && dof < last_owned_edge) {
        processed.push_back(dof);
        edge_lon.push_back(face_lon[4 * cell + v1]);
        edge_lon.push_back(face_lon[4 * cell + v2]);
        edge_lat.push_back(face_lat[4 * cell + v1]);
        edge_lat.push_back(face_lat[4 * cell + v2]);
      }
    }
  }
  std::vector<double> bnd_node_lon(node_lon.begin(), node_lon.begin() + owned_nodes),
      bnd_node_lat(node_lat.begin(), node_lat.begin() + owned_nodes);

  // Global 2D indices of the owned vertices, edges and cells, in dof order.
  std::vector<int> vert_index(owned_nodes, -1), edge_index(w2h.last_dof_owned() / nlayers, -1), cell_index(ncells);
  for (int cell = 0; cell < ncells; ++cell) {
    for (int v = 0; v < 4; ++v)
      if (mesh.is_vertex_owned(v, cell)) vert_index[w0.dofmap_host(cell, v) / nfull] = lm.vert_gid[lm.vert_on_cell[cell][v]];
    for (int e = 0; e < 4; ++e)
      if (mesh.is_edge_owned(e, cell)) edge_index[w2h.dofmap_host(cell, e) / nlayers] = lm.edge_gid[lm.edge_on_cell[cell][e]];
    cell_index[cell] = lm.gid_from_lid[cell];
  }

  const bool prime = mesh_name.empty();
  const std::string pre = prime ? "" : mesh_name + "_", ugrid = prime ? "Mesh2d" : mesh_name;
  init_ugrid_domain(pre + "node", w0, w0, sample, bnd_node_lon, bnd_node_lat, ugrid, 1, vert_index);
  init_ugrid_domain(pre + "edge", w2h, w0, sample, edge_lon, edge_lat, ugrid, 2, edge_index);
  init_ugrid_domain(pre + "face", w3, w0, sample, face_lon, face_lat, ugrid, 4, cell_index);
  init_ugrid_domain(pre + "node_cf", w0, w0, sample, bnd_node_lon, bnd_node_lat, pre + "node_cf", 1, vert_index);
  init_ugrid_domain(pre + "edge_cf", w2h, w0, sample, edge_lon, edge_lat, pre + "edge_cf", 2, edge_index);
  init_ugrid_domain(pre + "face_cf", w3, w0, sample, face_lon, face_lat, pre + "face_cf", 4, cell_index);
  if (!prime) return;

  // The Fortran makes a legacy domain for each of its seven spaces on every mesh; only the checkpoints of planar, periodic meshes use any
  // (handle_legacy_fields), and only these three. XIOS writes no domain that no field is on.
  if (!mesh.is_spherical() && lm.topology_periodic) {
    init_legacy_domain("legacy_W2", *spaces.get_fs(meshes.prime, 0, 0, FsKind::W2), w0, sample, false);
    init_legacy_domain("legacy_W3", w3, w0, sample, true);
    init_legacy_domain("legacy_Wtheta", *spaces.get_fs(meshes.prime, 0, 0, FsKind::Wtheta), w0, sample, true);
  }

  // init_xios_dimensions: the vertical axes.
  init_axis("vert_axis_full_levels", w0);
  init_axis("vert_axis_half_levels", w3);
  init_axis("radiation_levels", w0);
}

class XiosOutput final : public Output {
 public:
  XiosOutput(const XiosSetup& s, const Meshes& meshes, FunctionSpaceCollection& spaces, const Coordinates& c)
      : setup_(s), meshes_(&meshes), spaces_(&spaces), coordinates_(&c) {
    // lfric_xios_initialise (communicator not split): XIOS makes the
    // model's communicator; it holds the same ranks in the same order.
    MPI_Fint local = MPI_Comm_c2f(MPI_COMM_NULL), returned = 0;
    cxios_init_client(s.client_id.c_str(), len(s.client_id), &local, &returned);
    comm_ = MPI_Comm_f2c(returned);

    // initialise_xios_context
    log_event("Initialising XIOS context: " + s.context_id, LogLevel::Debug);
    cxios_context_initialize(s.context_id.c_str(), len(s.context_id), &returned);
    cxios_context_handle_create(&context_, s.context_id.c_str(), len(s.context_id));
    cxios_context_set_current(context_, false);

    // init_xios_calendar (a step calendar; start_at_zero false)
    Ptr calendar;
    cxios_get_current_calendar_wrapper(&calendar);
    cxios_set_calendar_wrapper_timestep(calendar, seconds(s.seconds_per_step));
    cxios_update_calendar_timestep(calendar);
    const cxios_date origin = parse_date(s.calendar_origin);
    cxios_date start = parse_date(s.calendar_start);
    cxios_set_calendar_wrapper_type(calendar, s.calendar_type.c_str(), len(s.calendar_type));
    cxios_create_calendar(calendar);
    cxios_set_calendar_wrapper_date_start_date(calendar, start);
    cxios_set_calendar_wrapper_date_time_origin(calendar, origin);
    // init_xios_calendar: the start date is moved on by the steps since step zero (a restart starts after its checkpoint's)
    if (s.first_step != 1) {
      if (s.calendar_type != "gregorian") throw std::runtime_error("io: runs that do not start at step 1 are ported for the Gregorian calendar only");
      start = add_seconds(start, s.seconds_per_step * (s.first_step - 1));
    }
    cxios_set_calendar_wrapper_date_start_date(calendar, start);
    clock_step_ = s.first_step - 1;

    init_mesh_domains(meshes, spaces, c);
    for (const XiosSetup::ExtraMesh& m : s.extra_meshes) init_mesh_domains(*m.meshes, spaces, *m.coordinates, m.name);

    // setup_xios_files
    Ptr files;
    cxios_filegroup_handle_create(&files, "file_definition", len("file_definition"));
    // (The convention comes from each file's XML definition; the reference
    // LFRic sets only the description here.)
    const std::string description = "LFRic file format " + s.file_version;
    cxios_set_filegroup_description(files, description.c_str(), len(description));
    if (s.initial_file) register_written_file("lfric_initial", 0);
    bool first_time = true;
    for (const std::string& id : s.diag_files) register_diagnostics_file(id, first_time);
    // (init_gungho_files' order: the read files, the checkpoint files written, then the checkpoint read)
    for (const XiosSetup::ReadFile& f : s.read_files)
      if (f.id != "lfric_checkpoint_read") register_read_file(f);
    for (const XiosSetup::CheckpointFile& f : s.checkpoint_files) register_checkpoint_file(f);
    for (const XiosSetup::ReadFile& f : s.read_files)
      if (f.id == "lfric_checkpoint_read") register_read_file(f);
    // before_context_close: the persistor's restart fields
    for (const std::string& name : s.restart_fields) add_dictionary_copy("lfric_checkpoint_read", "restart_" + name, name, true, legacy_domain(name));

    // before_context_close: set_variable("DT", ...), the time step in the XML's expressions ($DT * convection__conv_rain), 0 in the file itself;
    // tolerant of XML without it
    bool has_dt = false;
    cxios_set_variable_data_k8("DT", 2, static_cast<double>(s.seconds_per_step), &has_dt);

    // before_context_close: set_axis_dimension and set_zoom_axis_attr, tolerant of missing ids
    for (const auto& [id, dim] : s.axis_dimensions) {
      bool valid = false;
      cxios_axis_valid_id(&valid, id.c_str(), len(id));
      if (!valid) continue;
      Ptr axis;
      cxios_axis_handle_create(&axis, id.c_str(), len(id));
      cxios_set_axis_n_glo(axis, dim);
    }
    for (const XiosSetup::ZoomAxis& z : s.zoom_axes) {
      bool valid = false;
      cxios_zoom_axis_valid_id(&valid, z.id.c_str(), len(z.id));
      if (!valid) continue;
      Ptr zoom;
      cxios_zoom_axis_handle_create(&zoom, z.id.c_str(), len(z.id));
      cxios_set_zoom_axis_begin(zoom, z.begin);
      cxios_set_zoom_axis_n(zoom, z.n);
    }

    // close_context_definition
    cxios_context_close_definition();
  }

  void advance(const int timestep) override {
    clock_step_ = timestep;
    cxios_update_calendar(clock_step_);
  }

  bool is_active(const std::string& id) override {
    if (setup_.diag_always_on_sampling) return true;
    return in_output_file(id);
  }

  bool in_output_file(const std::string& id) override {
    bool valid = false;
    cxios_field_valid_id(&valid, id.c_str(), len(id));
    if (!valid) throw std::runtime_error("Invalid XIOS field:" + id);
    Ptr field;
    cxios_field_handle_create(&field, id.c_str(), len(id));
    bool active = false;
    cxios_field_is_active(field, true, &active);
    return active;
  }

  // Whether the field's domain_ref starts with "legacy_" (read_field_generic, write_field_generic).
  bool on_legacy_domain(const std::string& id) override {
    Ptr field;
    cxios_field_handle_create(&field, id.c_str(), len(id));
    if (!cxios_is_defined_field_domain_ref(field)) return false;
    char buf[256];
    std::memset(buf, 0, sizeof buf);
    cxios_get_field_domain_ref(field, buf, sizeof buf - 1);
    return std::strncmp(buf, "legacy_", 7) == 0;
  }

  // Port of write_field_generic and format_field: level by level, the owned
  // columns in order.
  void write(const std::string& id, const Field& f) override {
    if (!is_active(id)) return;
    const FunctionSpace& fs = f.fs();
    const int undf = fs.last_dof_owned();
    if (on_legacy_domain(id)) {  // (the dofs as they are)
      std::vector<r_def> v = host_values(f);
      cxios_write_data_k82(id.c_str(), len(id), v.data(), 1, undf, -1);
      return;
    }
    const int vdim = static_cast<int>(levels_of(fs).size()), hdim = undf / vdim;
    if (hdim * vdim != undf) throw std::runtime_error("assertion failed for field " + id + ": hdim*vdim == undf");
    const std::vector<r_def> v = host_values(f);
    std::vector<double> data(undf);
    for (int i = 0; i < vdim; ++i)
      for (int j = 0; j < hdim; ++j) data[static_cast<std::size_t>(i) * hdim + j] = v[static_cast<std::size_t>(j) * vdim + i];
    cxios_write_data_k82(id.c_str(), len(id), data.data(), vdim, hdim, -1);
  }

  // write_field_generic for a field the physics store holds: format_field's transpose of the (vdim, hdim) matrix, then the send.
  void write_columns(const std::string& id, const double* values, const int vdim, const int hdim) override {
    if (!is_active(id)) return;
    std::vector<double> data(static_cast<std::size_t>(vdim) * hdim);
    for (int i = 0; i < vdim; ++i)
      for (int j = 0; j < hdim; ++j) data[static_cast<std::size_t>(i) * hdim + j] = values[static_cast<std::size_t>(j) * vdim + i];
    cxios_write_data_k82(id.c_str(), len(id), data.data(), vdim, hdim, -1);
  }

  void write_values(const std::string& id, const double* values, const int n) override {
    if (!is_active(id)) return;
    std::vector<double> data(values, values + n);
    cxios_write_data_k82(id.c_str(), len(id), data.data(), 1, n, -1);
  }

  std::vector<double> recv(const std::string& id, const int n) override {
    bool valid = false;
    cxios_field_valid_id(&valid, id.c_str(), len(id));
    if (!valid) throw std::runtime_error("io: no XIOS field '" + id + "' to read");
    std::vector<double> data(static_cast<std::size_t>(n));
    log_event("Reading from XIOS field [" + id + "]", LogLevel::Trace);
    cxios_read_data_k81(id.c_str(), len(id), data.data(), n);
    return data;
  }

  bool field_valid(const std::string& id) override {
    bool valid = false;
    cxios_field_valid_id(&valid, id.c_str(), len(id));
    return valid;
  }

  int domain_ni(const std::string& id) override {
    Ptr domain;
    cxios_domain_handle_create(&domain, id.c_str(), len(id));
    int ni = 0;
    cxios_get_domain_ni(domain, &ni);
    return ni;
  }

  int axis_n_glo(const std::string& id) override {
    Ptr axis;
    cxios_axis_handle_create(&axis, id.c_str(), len(id));
    int n = 0;
    cxios_get_axis_n_glo(axis, &n);
    return n;
  }

  std::vector<double> axis_values(const std::string& id) override {
    bool valid = false;
    cxios_axis_valid_id(&valid, id.c_str(), len(id));
    if (!valid) throw std::runtime_error("XIOS: the XML has no axis " + id);
    Ptr axis;
    cxios_axis_handle_create(&axis, id.c_str(), len(id));
    if (!cxios_is_defined_axis_value(axis)) throw std::runtime_error("XIOS: the axis " + id + " has no values");
    int n = axis_n_glo(id);
    std::vector<double> values(static_cast<std::size_t>(n));
    cxios_get_axis_value(axis, values.data(), &n);
    return values;
  }

  std::string field_axis_ref(const std::string& id) override {
    Ptr field;
    cxios_field_handle_create(&field, id.c_str(), len(id));
    if (!cxios_is_defined_field_axis_ref(field)) return std::string();
    char buf[256];
    std::memset(buf, 0, sizeof buf);
    cxios_get_field_axis_ref(field, buf, sizeof buf - 1);
    std::string v(buf);
    while (!v.empty() && (v.back() == ' ' || v.back() == '\0')) v.pop_back();
    return v;
  }

  void read_in_context(const std::string& context_id, const std::string& file_id, const std::string& path, const int clock_step,
                       const std::vector<ContextField>& fields) override {
    // initialise_xios_context
    log_event("Initialising XIOS context: " + context_id, LogLevel::Debug);
    MPI_Fint fcomm = MPI_Comm_c2f(comm_);
    cxios_context_initialize(context_id.c_str(), len(context_id), &fcomm);
    Ptr context;
    cxios_context_handle_create(&context, context_id.c_str(), len(context_id));
    cxios_context_set_current(context, false);
    // init_xios_calendar with start_at_zero: the start date moved on by the model clock's steps, the context's clock at zero
    Ptr calendar;
    cxios_get_current_calendar_wrapper(&calendar);
    cxios_set_calendar_wrapper_timestep(calendar, seconds(setup_.seconds_per_step));
    cxios_update_calendar_timestep(calendar);
    const cxios_date origin = parse_date(setup_.calendar_origin);
    cxios_date start = parse_date(setup_.calendar_start);
    cxios_set_calendar_wrapper_type(calendar, setup_.calendar_type.c_str(), len(setup_.calendar_type));
    cxios_create_calendar(calendar);
    cxios_set_calendar_wrapper_date_start_date(calendar, start);
    cxios_set_calendar_wrapper_date_time_origin(calendar, origin);
    if (clock_step != 0) {
      if (setup_.calendar_type != "gregorian") throw std::runtime_error("io: a context started after step zero is ported for the Gregorian calendar only");
      start = add_seconds(start, setup_.seconds_per_step * clock_step);
    }
    cxios_set_calendar_wrapper_date_start_date(calendar, start);
    // init_xios_dimensions
    init_mesh_domains(*meshes_, *spaces_, *coordinates_);
    // setup_xios_files: the file, with its fields (register_with_context, operation once; each field's register)
    Ptr definition, file;
    cxios_filegroup_handle_create(&definition, "file_definition", len("file_definition"));
    const std::string description = "LFRic file format " + setup_.file_version;
    cxios_set_filegroup_description(definition, description.c_str(), len(description));
    cxios_xml_tree_add_file(definition, &file, file_id.c_str(), len(file_id));
    cxios_set_file_name(file, path.c_str(), len(path));
    cxios_set_file_type(file, "one_file", 8);
    cxios_set_file_mode(file, "read", 4);
    cxios_set_file_convention(file, "UGRID", 5);
    cxios_set_file_convention_str(file, "CF-1.12 UGRID-1.0", 17);
    cxios_set_file_time_counter(file, "none", 4);
    cxios_set_file_output_freq(file, seconds(setup_.seconds_per_step));
    const std::string group_id = file_id + "_field_group";
    Ptr group;
    cxios_xml_tree_add_fieldgrouptofile(file, &group, group_id.c_str(), len(group_id));
    cxios_set_file_read_metadata_par(file, true);
    cxios_set_fieldgroup_read_access(group, true);
    cxios_set_fieldgroup_operation(group, "once", 4);
    for (const ContextField& cf : fields) register_code_field(group, cf.id, *cf.field);
    cxios_set_fieldgroup_enabled(group, true);
    cxios_set_file_enabled(file, true);
    // close_context_definition, then recv_fields (the context's first read)
    log_event("XIOS context definition closing", LogLevel::Debug);
    MPI_Barrier(comm_);
    cxios_context_close_definition();
    log_event("XIOS context definition closed", LogLevel::Debug);
    for (const ContextField& cf : fields) {
      log_event("Recieving data from XIOS field [" + cf.id + "] to model field [" + cf.field->name() + "]", LogLevel::Trace);
      read_field(cf.id, *cf.field);
    }
    // finalise_xios_context, and the main context current again
    log_event("Finalising XIOS context: " + context_id, LogLevel::Debug);
    cxios_context_finalize();
    cxios_context_set_current(context_, false);
  }

  void finalise() override {
    if (finalised_) return;
    finalised_ = true;
    log_event("Finalising XIOS context: " + setup_.context_id, LogLevel::Debug);
    cxios_context_finalize();
    if (!meshes_->prime->is_spherical() && setup_.file_convention == "UGRID") {
      MPI_Barrier(comm_);  // (init_wait: every file is closed)
      fix_planar_coordinates();
    }
    cxios_finalize();
  }

  // Not while an exception unwinds: XIOS finalisation is collective, and the process that threw (a CUDA allocation
  // failure, say) would wait for the others, which are still in the model; the catch in main then calls MPI_Abort.
  ~XiosOutput() override {
    if (std::uncaught_exceptions() == 0) finalise();
  }

 private:
  // Port of finalise_xios_context's process_output_file for a planar mesh: the coordinates in the UGRID files that the model named
  // (its diagnostic files and lfric_initial; the checkpoints have no Mesh2d) are lengths, scaled by xyz_scaling_factor.
  void fix_planar_coordinates() const {
    if (parallel::rank() != 0) return;
    for (const std::string& name : written_paths_) {
      const std::string path = name + ".nc";
      int ncid = 0, var = 0;
      std::FILE* f = std::fopen(path.c_str(), "rb");
      if (!f) continue;  // (nothing was written to it)
      std::fclose(f);
      const auto check = [&](const int status) {
        if (status != NC_NOERR) throw std::runtime_error("io: the coordinates of " + path + ": " + nc_strerror(status));
      };
      check(nc_open(path.c_str(), NC_WRITE, &ncid));
      if (nc_inq_varid(ncid, "Mesh2d", &var) == NC_NOERR) {
        const int redef = nc_redef(ncid);
        if (redef != NC_EINDEFINE) check(redef);
        for (const char* on : {"node", "edge", "face"})
          for (const std::string axis : {"x", "y"}) {
            check(nc_inq_varid(ncid, (std::string("Mesh2d_") + on + "_" + axis).c_str(), &var));
            const std::string standard = "projection_" + axis + "_coordinate", description = axis + " coordinate of projection";
            const double scale = 1.0 / xyz_scaling_factor;
            check(nc_put_att_text(ncid, var, "standard_name", standard.size(), standard.c_str()));
            check(nc_put_att_text(ncid, var, "long_name", description.size(), description.c_str()));
            check(nc_put_att_text(ncid, var, "units", 1, "m"));
            check(nc_put_att_double(ncid, var, "scale_factor", NC_DOUBLE, 1, &scale));
          }
      }
      check(nc_close(ncid));
    }
  }

  // The legacy domain of a checkpoint field (setup_.legacy_checkpoint_fields), empty for none.
  std::string legacy_domain(const std::string& name) const {
    const auto it = setup_.legacy_checkpoint_fields.find(name);
    return it == setup_.legacy_checkpoint_fields.end() ? std::string() : it->second;
  }

  // Port of add_field (lfric_xios_metafile_mod) with id_as_name: a field `field_id` in the file `file_id`, a copy of the
  // dictionary field `name` (its precision, its grid or domain on the "_cf" domains, its axis), operation "once"; a
  // restart field (mode RESTARTING) is also given read_access.
  // With `legacy_domain` (handle_legacy_fields) the field is on that domain, and on no axis.
  void add_dictionary_copy(const std::string& file_id, const std::string& field_id, const std::string& name, const bool restart,
                           const std::string& legacy_domain) {
    bool field_valid = false;
    cxios_field_valid_id(&field_valid, field_id.c_str(), len(field_id));
    if (field_valid) {  // (old style checkpoint configuration: enable the field)
      Ptr field;
      cxios_field_handle_create(&field, field_id.c_str(), len(field_id));
      cxios_set_field_enabled(field, true);
      if (restart) cxios_set_field_read_access(field, true);
      return;
    }
    bool dict_valid = false;
    cxios_field_valid_id(&dict_valid, name.c_str(), len(name));
    // (a legacy field need not be in the dictionary: "u" is not)
    if (!dict_valid && legacy_domain.empty()) throw std::runtime_error("io: no XIOS field '" + name + "' in the dictionary for the checkpoint");
    Ptr file, dict = 0, field;
    cxios_file_handle_create(&file, file_id.c_str(), len(file_id));
    if (dict_valid) cxios_field_handle_create(&dict, name.c_str(), len(name));
    cxios_xml_tree_add_fieldtofile(file, &field, field_id.c_str(), len(field_id));
    // the precision of the dictionary field (else the group's, else the model's 8 bytes)
    int prec = 8;
    if (dict_valid && cxios_is_defined_field_prec(dict)) cxios_get_field_prec(dict, &prec);
    cxios_set_field_name(field, name.c_str(), len(name));
    cxios_set_field_prec(field, prec);
    cxios_set_field_operation(field, "once", 4);
    const auto get = [&](bool (*defined)(Ptr), void (*get_attr)(Ptr, char*, int)) {
      if (!defined(dict)) return std::string();
      char buf[256];
      std::memset(buf, 0, sizeof buf);
      get_attr(dict, buf, sizeof buf - 1);
      std::string v(buf);
      while (!v.empty() && (v.back() == ' ' || v.back() == '\0')) v.pop_back();
      return v;
    };
    if (!legacy_domain.empty()) {
      cxios_set_field_domain_ref(field, legacy_domain.c_str(), len(legacy_domain));
    } else if (const std::string grid = get(cxios_is_defined_field_grid_ref, cxios_get_field_grid_ref); !grid.empty()) {
      const std::string g = grid + "_cf";
      cxios_set_field_grid_ref(field, g.c_str(), len(g));
    } else {
      const std::string domain = get(cxios_is_defined_field_domain_ref, cxios_get_field_domain_ref);
      const std::string axis = get(cxios_is_defined_field_axis_ref, cxios_get_field_axis_ref);
      if (!domain.empty()) {
        const std::string d = domain + "_cf";
        cxios_set_field_domain_ref(field, d.c_str(), len(d));
      }
      if (!axis.empty()) cxios_set_field_axis_ref(field, axis.c_str(), len(axis));
    }
    if (restart) cxios_set_field_read_access(field, true);
  }

  // Port of lfric_xios_file_type's register_with_context for a file in read mode with no field list (every input file of
  // init_gungho_files): the XML's file, named, one_file, read mode, its convention and output frequency, and its field
  // group with read_access.
  void register_read_file(const XiosSetup::ReadFile& f) {
    Ptr definition, file;
    cxios_filegroup_handle_create(&definition, "file_definition", len("file_definition"));
    bool valid = false;
    cxios_file_valid_id(&valid, f.id.c_str(), len(f.id));
    if (valid) {
      cxios_file_handle_create(&file, f.id.c_str(), len(f.id));
    } else {
      cxios_xml_tree_add_file(definition, &file, f.id.c_str(), len(f.id));
    }
    cxios_set_file_name(file, f.path.c_str(), len(f.path));
    cxios_set_file_type(file, "one_file", 8);
    cxios_set_file_mode(file, "read", 4);
    // the convention: the XML's if it names one, else CF if the model asks for it, else UGRID
    bool cf = f.cf;
    if (cxios_is_defined_file_convention(file)) {
      char buf[64];
      std::memset(buf, 0, sizeof buf);
      cxios_get_file_convention(file, buf, sizeof buf - 1);
      std::string c(buf);
      while (!c.empty() && (c.back() == ' ' || c.back() == '\0')) c.pop_back();
      if (c == "CF") cf = true;
      else if (c == "UGRID") cf = false;
    }
    if (cf) {
      cxios_set_file_convention(file, "CF", 2);
      cxios_set_file_convention_str(file, "CF-1.12", 7);
    } else {
      cxios_set_file_convention(file, "UGRID", 5);
      cxios_set_file_convention_str(file, "CF-1.12 UGRID-1.0", 17);
    }
    // (no input file is a time series to LFRic: its operation is never OPERATION_TIMESERIES)
    cxios_set_file_time_counter(file, "none", 4);
    const bool xml_freq = cxios_is_defined_file_output_freq(file);
    if (f.freq_ts != -999) {
      if (xml_freq) {
        log_event("Frequency for file [" + f.id + "] defined in both LFRic and XIOS, defaulting to XIOS iodef.xml value", LogLevel::Warning);
      } else {
        cxios_set_file_output_freq(file, seconds(f.freq_ts * setup_.seconds_per_step));
      }
    } else if (!xml_freq) {
      throw std::runtime_error("Frequency for file [" + f.id + "] not defined in XIOS or LFRic");
    }
    const std::string group_id = f.field_group_id.empty() ? f.id + "_field_group" : f.field_group_id;
    Ptr group;
    bool group_valid = false;
    cxios_fieldgroup_valid_id(&group_valid, group_id.c_str(), len(group_id));
    if (group_valid) {
      cxios_fieldgroup_handle_create(&group, group_id.c_str(), len(group_id));
    } else {
      cxios_xml_tree_add_fieldgrouptofile(file, &group, group_id.c_str(), len(group_id));
    }
    cxios_set_file_read_metadata_par(file, true);
    cxios_set_fieldgroup_read_access(group, true);
    cxios_set_fieldgroup_enabled(group, true);
    cxios_set_file_enabled(file, true);
  }

  // Ports of lfric_xios_file_type's register_with_context for a checkpoint file (CF convention, written once) and of
  // add_field (lfric_xios_metafile_mod) for each field the persistor puts in it.
  void register_checkpoint_file(const XiosSetup::CheckpointFile& f) {
    Ptr definition, file;
    cxios_filegroup_handle_create(&definition, "file_definition", len("file_definition"));
    bool valid = false;
    cxios_file_valid_id(&valid, f.id.c_str(), len(f.id));
    if (valid) {
      cxios_file_handle_create(&file, f.id.c_str(), len(f.id));
    } else {
      cxios_xml_tree_add_file(definition, &file, f.id.c_str(), len(f.id));
    }
    cxios_set_file_name(file, f.path.c_str(), len(f.path));
    cxios_set_file_type(file, "one_file", 8);
    cxios_set_file_mode(file, "write", 5);
    if (!cxios_is_defined_file_convention(file)) {
      cxios_set_file_convention(file, "CF", 2);
      cxios_set_file_convention_str(file, "CF-1.12", 7);
    }
    cxios_set_file_time_counter(file, "none", 4);
    if (cxios_is_defined_file_output_freq(file)) {
      log_event("Frequency for file [" + f.id + "] defined in both LFRic and XIOS, defaulting to XIOS iodef.xml value", LogLevel::Warning);
    } else {
      cxios_set_file_output_freq(file, seconds(f.step * setup_.seconds_per_step));
    }
    // the field group "checkpoint_fields": the iodef's, else a new one under the file
    const std::string group_id = "checkpoint_fields";
    Ptr group;
    bool group_valid = false;
    cxios_fieldgroup_valid_id(&group_valid, group_id.c_str(), len(group_id));
    if (group_valid) {
      cxios_fieldgroup_handle_create(&group, group_id.c_str(), len(group_id));
    } else {
      cxios_xml_tree_add_fieldgrouptofile(file, &group, group_id.c_str(), len(group_id));
    }

    for (const std::string& name : f.fields) add_dictionary_copy(f.id, f.id + "_" + name, name, false, legacy_domain(name));
    cxios_set_fieldgroup_enabled(group, true);
    cxios_set_file_enabled(file, true);
  }

  // Port of lfric_xios_field_type's register for a field made in code (in a context with no XML): named by its id, on its
  // space's grid (a new grid of the face or edge domain and the vertical axis, made once), 8-byte precision.
  void register_code_field(Ptr group, const std::string& id, const Field& f) {
    const FunctionSpace& fs = f.fs();
    if (fs.ndata() != 1) throw std::runtime_error("io: a multidata field made in code (" + id + ") is not ported");
    std::string domain_id, axis_id, grid_id;
    switch (fs.kind()) {
      case FsKind::W0: domain_id = "node"; axis_id = "vert_axis_full_levels"; grid_id = "w0_grid"; break;
      case FsKind::W2H: domain_id = "edge"; axis_id = "vert_axis_half_levels"; grid_id = "w2h_grid"; break;
      case FsKind::W2V: domain_id = "face"; axis_id = "vert_axis_full_levels"; grid_id = "w2v_grid"; break;
      case FsKind::Wtheta: domain_id = "face"; axis_id = "vert_axis_full_levels"; grid_id = "wtheta_grid"; break;
      case FsKind::W3: domain_id = "face"; axis_id = "vert_axis_half_levels"; grid_id = "w3_grid"; break;
      default: throw std::runtime_error("io: a field made in code on this space (" + id + ") is not ported");
    }
    Ptr field;
    cxios_xml_tree_add_field(group, &field, id.c_str(), len(id));
    cxios_set_field_name(field, id.c_str(), len(id));
    if (fs.mesh().nlayers() == 1) {
      cxios_set_field_domain_ref(field, domain_id.c_str(), len(domain_id));
    } else {
      bool valid = false;
      cxios_grid_valid_id(&valid, grid_id.c_str(), len(grid_id));
      if (!valid) {
        Ptr grids, grid, domain, axis;
        cxios_gridgroup_handle_create(&grids, "grid_definition", len("grid_definition"));
        cxios_xml_tree_add_grid(grids, &grid, grid_id.c_str(), len(grid_id));
        cxios_xml_tree_add_domaintogrid(grid, &domain, "NONE", -1);
        cxios_set_domain_domain_ref(domain, domain_id.c_str(), len(domain_id));
        cxios_xml_tree_add_axistogrid(grid, &axis, "NONE", -1);
        cxios_set_axis_axis_ref(axis, axis_id.c_str(), len(axis_id));
      }
      cxios_set_field_grid_ref(field, grid_id.c_str(), len(grid_id));
    }
    cxios_set_field_prec(field, 8);
  }

  // Port of register_diagnostics_file.
  // register_with_context for a file the model writes under its own name (`id`), every freq_ts steps unless the XML says otherwise (0: the
  // XML has to; a file that is not in the XML is then left out).
  void register_written_file(const std::string& id, const int freq_ts) {
    Ptr definition, file;
    bool valid = false;
    cxios_file_valid_id(&valid, id.c_str(), len(id));
    if (valid) {
      cxios_file_handle_create(&file, id.c_str(), len(id));
    } else {
      if (freq_ts == 0) return;
      cxios_filegroup_handle_create(&definition, "file_definition", len("file_definition"));
      cxios_xml_tree_add_file(definition, &file, id.c_str(), len(id));
    }
    cxios_set_file_name(file, id.c_str(), len(id));
    cxios_set_file_type(file, "one_file", 8);
    cxios_set_file_mode(file, "write", 5);
    if (!cxios_is_defined_file_convention(file)) cxios_set_file_convention(file, "UGRID", 5);
    char buf[64];
    std::memset(buf, 0, sizeof buf);
    cxios_get_file_convention(file, buf, sizeof buf - 1);
    const std::string convention = std::string(buf).rfind("CF", 0) == 0 ? "CF-1.12" : "CF-1.12 UGRID-1.0";
    cxios_set_file_convention_str(file, convention.c_str(), len(convention));
    cxios_set_file_time_counter(file, "none", 4);
    if (!cxios_is_defined_file_output_freq(file)) {
      if (freq_ts <= 0) throw std::runtime_error("Frequency for file [" + id + "] not defined in XIOS or LFRic");
      cxios_set_file_output_freq(file, seconds(freq_ts * setup_.seconds_per_step));
    }
    const std::string group_id = id + "_field_group";
    Ptr group;
    bool group_valid = false;
    cxios_fieldgroup_valid_id(&group_valid, group_id.c_str(), len(group_id));
    if (!group_valid) cxios_xml_tree_add_fieldgrouptofile(file, &group, group_id.c_str(), len(group_id));
    written_paths_.push_back(id);
  }

  void register_diagnostics_file(const std::string& id, bool& first_time) {
    bool valid = false;
    cxios_file_valid_id(&valid, id.c_str(), len(id));
    if (!valid) {
      // (register_with_context: the file is then made here. It has no fields, so XIOS writes nothing to it, and the diagnostic groups below
      // are not set up. The suite's tasks are like this: they name lfric_diag, and their XML calls its files something else)
      register_written_file(id, setup_.diagnostic_frequency);
      return;
    }
    Ptr file;
    cxios_file_handle_create(&file, id.c_str(), len(id));
    char name[1024];
    std::memset(name, 0, sizeof name);
    if (cxios_is_defined_file_name(file)) cxios_get_file_name(file, name, sizeof name - 1);
    std::string path(name);
    while (!path.empty() && (path.back() == ' ' || path.back() == '\0')) path.pop_back();
    written_paths_.push_back(path.empty() ? id : path);  // (get_file_name)
    cxios_set_file_time_counter(file, "exclusive", 9);
    cxios_set_file_time_counter_name(file, "time", 4);
    if (id == setup_.diag_main_file) {
      if (setup_.diagnostic_frequency <= 0) throw std::runtime_error("non-positive frequency for file " + id);
      cxios_set_file_output_freq(file, seconds(setup_.diagnostic_frequency * setup_.seconds_per_step));
    }
    if (first_time) {
      first_time = false;
      for (const std::string group : {"diagnostic_fields", "diag_int_fields"}) {
        bool ok = false;
        cxios_fieldgroup_valid_id(&ok, group.c_str(), len(group));
        if (!ok) continue;
        Ptr g;
        cxios_fieldgroup_handle_create(&g, group.c_str(), len(group));
        cxios_set_fieldgroup_default_value(g, group == "diagnostic_fields" ? RMDI : -32768.0);
        if (!setup_.diag_always_on_sampling) cxios_set_fieldgroup_check_if_active(g, true);
      }
    }
  }

  XiosSetup setup_;
  const Meshes* meshes_;
  FunctionSpaceCollection* spaces_;
  const Coordinates* coordinates_;
  Ptr context_ = nullptr;  // the main context
  MPI_Comm comm_ = MPI_COMM_NULL;
  int clock_step_ = 0;
  bool finalised_ = false;
  std::vector<std::string> written_paths_;  // the files named by the model or its diag_active_files, without the .nc
};

}  // namespace

std::unique_ptr<Output> make_xios_output(const XiosSetup& setup, const Meshes& meshes, FunctionSpaceCollection& spaces,
                                         const Coordinates& coordinates) {
  return std::make_unique<XiosOutput>(setup, meshes, spaces, coordinates);
}

}  // namespace lfric::io
