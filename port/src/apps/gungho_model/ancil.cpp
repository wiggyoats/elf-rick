// Ancillary files: see ancil.hpp.
#include "apps/gungho_model/ancil.hpp"

#include <netcdf.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "io/output.hpp"
#include "science/builtins.hpp"

namespace gungho_model::ancil {

using namespace lfric;

namespace {

void check(const int status, const std::string& what) {
  if (status != NC_NOERR) throw std::runtime_error("ancillary: NetCDF error (" + what + "): " + nc_strerror(status));
}

}  // namespace

std::string file_path(const Settings& s, const std::string& key) {
  const auto it = s.ancil.path.find(key);
  if (it == s.ancil.path.end() || it->second.empty()) throw std::runtime_error("ancillary: no path for " + key);
  return (key.rfind("easy_", 0) == 0 ? s.ancil.easy_directory : s.ancil.directory) + "/" + it->second + ".nc";
}

Variable read_variable(const std::string& path, const std::string& variable) {
  int ncid = 0, varid = 0, ndims = 0;
  check(nc_open(path.c_str(), NC_NOWRITE, &ncid), "open " + path);
  check(nc_inq_varid(ncid, variable.c_str(), &varid), path + ": variable " + variable);
  check(nc_inq_varndims(ncid, varid, &ndims), variable);
  int dimids[NC_MAX_VAR_DIMS];
  check(nc_inq_vardimid(ncid, varid, dimids), variable);
  Variable v;
  std::size_t n = 1;
  for (int d = 0; d < ndims; ++d) {
    std::size_t len = 0;
    check(nc_inq_dimlen(ncid, dimids[d], &len), variable);
    v.dims.push_back(len);
    n *= len;
  }
  v.values.resize(n);
  check(nc_get_var_double(ncid, varid, v.values.data()), variable);  // (a float variable converts exactly)
  check(nc_close(ncid), "close");
  return v;
}

namespace {
// <ancil_directory>/<path> of a &files key, as gungho_setup_io writes ancil_fname (no .nc)
std::string file_stem(const Settings& s, const std::string& key) {
  std::string p = file_path(s, key);
  return p.substr(0, p.size() - 3);
}
}  // namespace

void add_ancil_read_files(const Model& model, const NamelistFile& nml, std::vector<io::XiosSetup::ReadFile>& files) {
  const Settings& s = model.settings;
  const auto add = [&](const char* id, const char* key) { files.push_back({id, file_stem(s, key), -999, "", false}); };
  // (ancil_option fixed or updating; the static ancillaries only on a cold start from a dump)
  if (s.ancil.on && s.start_dump.on && !model.config.io.checkpoint_read) {
    if (nml.get_logical("jules_surface", "l_urban2t", false)) throw std::runtime_error("ancillaries: l_urban2t is not ported");
    add("orography_subgrid_ancil", "orography_subgrid_ancil_path");
    add("land_area_ancil", "land_area_ancil_path");
    add("surface_frac_ancil", "surface_frac_ancil_path");
    add("soil_ancil", "soil_ancil_path");
    if (nml.get_logical("jules_surface", "l_vary_z0m_soil", false)) add("soil_rough_ancil", "soil_rough_ancil_path");
    add("hydtop_ancil", "hydtop_ancil_path");
    const std::string glomap = nml.get_string("aerosol", "glomap_mode", "off");
    if (glomap == "dust_and_clim" || glomap == "ukca") add("soil_dust_ancil", "soil_dust_ancil_path");
    // (glomap_mode ukca with ancil_option updating: the single-time natural SO2 file, on a cold start)
    if (glomap == "ukca" && s.ancil.updating) add("emiss_so2_nat_ancil", "emiss_so2_nat_ancil_path");
  }
  if (s.orog_init_option == "ancil") {
    if (nml.get_logical("initialization", "coarse_orography_ancil", false))
      throw std::runtime_error("ancillaries: coarse_orography_ancil is not ported");
    add("orography_mean_ancil", "orography_mean_ancil_path");
  }
}

Field read_cells(const Model& model, const std::string& path, const std::string& variable,
                 const std::shared_ptr<const FunctionSpace>& fs) {
  const Variable v = read_variable(path, variable);
  const Mesh& mesh = fs->mesh();
  const std::size_t nface = static_cast<std::size_t>(mesh.local_mesh().ncells_global);
  if (v.dims.size() != 1 || v.dims[0] != nface)
    throw std::runtime_error("ancillary: " + variable + " of " + path + " is not one value per cell of the mesh");
  (void)model;
  Field f(fs, variable);
  Kokkos::View<r_def*, Kokkos::HostSpace> h("ancil", f.data().extent(0));
  Kokkos::deep_copy(h, 0.0);
  for (int cell = 0; cell < mesh.ncells_2d(); ++cell)
    h(fs->dofmap_host(cell, 0)) = v.values[static_cast<std::size_t>(mesh.gid_from_lid(cell))];
  Kokkos::deep_copy(f.data(), h);
  f.set_dirty();
  return f;
}

SurfaceAltitude read_surface_altitude(Model& model) {
  const Settings& s = model.settings;
  if (model.config.finite_element.coord_order != 2 || model.settings.orography_order != 2)
    throw std::runtime_error("gungho_model port: orography from the ancillary is ported for coord_order 2 and orography_order 2");
  if (!model.coarse_levels.empty())
    throw std::runtime_error("gungho_model port: orography from the ancillary is not ported with a multigrid chain");
  const auto fs = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W3);
  log_event("Initialise surface altitude: Read surface altitude from ancil.");
  SurfaceAltitude sa;
  if (read_with_netcdf()) {
    sa.w3 = read_cells(model, file_path(s, "orography_mean_ancil_path"), "surface_altitude", fs);
  } else {
    // init_altitude: the field surface_altitude of orography_mean_ancil (read_field_generic: the owned cells, halos dirty)
    if (!model.output) throw std::runtime_error("ancillary: reading the orography needs XIOS (use_xios_io)");
    sa.w3 = Field(fs, "surface_altitude");
    model.output->read_field("surface_altitude", sa.w3);
  }
  io::dump_read_field("ancil", "surface_altitude", sa.w3);
  // (surface_altitude_alg's kernel reads the W3 field in the cells to halo depth 1: the PSy layer's exchange)
  sa.w3.halo_exchange(1);

  // surface_altitude_alg: W0 (order 1) of the 2D mesh, zero, multiplicity (cells to halo depth 1), then each cell adds
  // its W3 value over the multiplicity to every node of W0 it holds, in cell order.
  const Mesh& mesh = *model.meshes.twod;
  const int ncells = mesh.ncells_2d();
  const int last = mesh.last_halo_cell(1);
  const auto w3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), sa.w3.data());
  std::vector<int> vert_mult, edge_mult;
  int max_vert = 0, max_edge = 0;
  for (int c = 0; c < ncells; ++c)
    for (int i = 0; i < 4; ++i) {
      max_vert = std::max(max_vert, mesh.vert_on_cell(i, c));
      max_edge = std::max(max_edge, mesh.edge_on_cell(i, c));
    }
  vert_mult.assign(max_vert + 1, 0);
  edge_mult.assign(max_edge + 1, 0);
  for (int c = 0; c < last; ++c)
    for (int i = 0; i < 4; ++i) {
      ++vert_mult[mesh.vert_on_cell(i, c)];
      ++edge_mult[mesh.edge_on_cell(i, c)];
    }
  std::vector<double> vert_val(max_vert + 1, 0.0), edge_val(max_edge + 1, 0.0);
  std::vector<double> interior(ncells, 0.0);
  for (int c = 0; c < last; ++c) {
    const double f = w3(fs->dofmap_host(c, 0));
    for (int i = 0; i < 4; ++i) {
      const int v = mesh.vert_on_cell(i, c), e = mesh.edge_on_cell(i, c);
      vert_val[v] = vert_val[v] + f / static_cast<double>(vert_mult[v]);
      edge_val[e] = edge_val[e] + f / static_cast<double>(edge_mult[e]);
    }
    interior[c] = interior[c] + f / 1.0;
  }
  // The nodes of W0 of order 1 in a cell: corners are the vertices SWB SEB NEB NWB, mid-sides the edges WB SB EB NB.
  sa.w0_nodes.assign(static_cast<std::size_t>(ncells) * 9, 0.0);
  for (int c = 0; c < ncells; ++c) {
    double* n = &sa.w0_nodes[static_cast<std::size_t>(c) * 9];
    n[0] = vert_val[mesh.vert_on_cell(0, c)];  // (x lo, y lo)
    n[2] = vert_val[mesh.vert_on_cell(1, c)];  // (x hi, y lo)
    n[8] = vert_val[mesh.vert_on_cell(2, c)];  // (x hi, y hi)
    n[6] = vert_val[mesh.vert_on_cell(3, c)];  // (x lo, y hi)
    n[3] = edge_val[mesh.edge_on_cell(0, c)];  // WB: x lo, y mid
    n[1] = edge_val[mesh.edge_on_cell(1, c)];  // SB: y lo, x mid
    n[5] = edge_val[mesh.edge_on_cell(2, c)];  // EB: x hi, y mid
    n[7] = edge_val[mesh.edge_on_cell(3, c)];  // NB: y hi, x mid
    n[4] = interior[c];
  }
  // assign_orography_field: "Ensure halo is clean": surf_alt_w0 is halo-exchanged to the mesh's full halo depth, so that the
  // nodes of every local cell (not just those the kernels reached, whose outer vertices and edges are summed over only part of
  // their cells) hold the owning process's values. The field is W0 of order 1 on the 2D mesh; its dofs per cell in the
  // dofmap's order are: the bottom and top faces' dof (the cell's own node), the bottom and top horizontal edges (W, S, E, N),
  // then the bottom and top vertices (SW, SE, NE, NW); the values are those of the bottom level.
  if (parallel::size() > 1) {
    const auto w0_fs = model.spaces.get_fs(model.meshes.twod, 1, 0, FsKind::W0);
    if (w0_fs->ndf() != 18) throw std::runtime_error("gungho_model port: unexpected dofs of W0 of order 1 on the 2D mesh");
    static constexpr int node_of[18] = {4, -1, 3, 1, 5, 7, -1, -1, -1, -1, 0, 2, 8, 6, -1, -1, -1, -1};
    Field w0(w0_fs, "surface_altitude_w0");
    Kokkos::View<r_def*, Kokkos::HostSpace> h("w0", w0.data().extent(0));
    Kokkos::deep_copy(h, 0.0);
    for (int c = 0; c < last; ++c)
      for (int df = 0; df < 18; ++df)
        if (node_of[df] >= 0) h(w0_fs->dofmap_host(c, df)) = sa.w0_nodes[static_cast<std::size_t>(c) * 9 + node_of[df]];
    Kokkos::deep_copy(w0.data(), h);
    w0.halo_exchange(mesh.halo_depth());
    Kokkos::deep_copy(h, w0.data());
    for (int c = 0; c < ncells; ++c)
      for (int df = 0; df < 18; ++df)
        if (node_of[df] >= 0) sa.w0_nodes[static_cast<std::size_t>(c) * 9 + node_of[df]] = h(w0_fs->dofmap_host(c, df));
  }
  // log_field_minmax: the global minimum and maximum over the dofs of the owned cells (W3: one per cell; W0: the nodes, which
  // are complete there: every cell of an owned cell's vertices lies within the halo of depth 1; a dof shared by cells of several
  // ranks is counted more than once, which a minimum and maximum do not mind).
  double lo = 1.0e300, hi = -1.0e300, w3lo = 1.0e300, w3hi = -1.0e300;
  for (int c = 0; c < fs->last_dof_owned(); ++c) {
    w3lo = std::min(w3lo, w3(fs->dofmap_host(c, 0)));
    w3hi = std::max(w3hi, w3(fs->dofmap_host(c, 0)));
    for (int i = 0; i < 9; ++i) {
      lo = std::min(lo, sa.w0_nodes[static_cast<std::size_t>(c) * 9 + i]);
      hi = std::max(hi, sa.w0_nodes[static_cast<std::size_t>(c) * 9 + i]);
    }
  }
  lo = parallel::global_min(lo);
  hi = parallel::global_max(hi);
  w3lo = parallel::global_min(w3lo);
  w3hi = parallel::global_max(w3hi);
  log_event("Min/max srf_alt_w3 = " + fortran_e(w3lo, 16, 8) + fortran_e(w3hi, 16, 8));
  log_event("Min/max srf_alt_w0 = " + fortran_e(lo, 16, 8) + fortran_e(hi, 16, 8));
  return sa;
}

void assign_orography(const Settings& s, const lfric::Config& config, const Coordinates& coords, const SurfaceAltitude& sa) {
  if (!coords.chi[0].fs().mesh().is_spherical() || coords.transform.xyz)
    throw std::runtime_error("gungho_model port: orography from the ancillary is ported for native spherical coordinates only");
  if (coords.transform.to_stretch) throw std::runtime_error("gungho_model port: orography on a stretched mesh is not ported");
  const FunctionSpace& fs = coords.chi[0].fs();
  auto chi_3 = Kokkos::create_mirror_view(coords.chi[2].data());
  Kokkos::deep_copy(chi_3, coords.chi[2].data());
  // (read from a copy: on the host the mirror is the field's own memory, and dofs shared between layers would move twice)
  const Kokkos::View<r_def*, Kokkos::HostSpace> chi_3_in("chi_3_in", chi_3.extent(0));
  Kokkos::deep_copy(chi_3_in, chi_3);
  const r_def domain_depth = config.extrusion.domain_height;
  const bool linear = s.stretching_method == "linear";
  const int nlayers = fs.nlayers(), ndf = fs.ndf(), nh = fs.element_order_h() + 1;
  if (nh != 2 && nh != 3) throw std::runtime_error("gungho_model port: orography from the ancillary needs chi of order 1 or 2");
  for (int cell = 0; cell < fs.ncell(); ++cell) {
    const double* nodes = &sa.w0_nodes[static_cast<std::size_t>(cell) * 9];
    for (int df = 0; df < ndf; ++df) {
      // the node's horizontal position in the reference cell, from the space's nodal points: 0, 0.5, 1 -> 0, 1, 2
      const auto& xi = fs.nodal_coords(df);
      const int px = static_cast<int>(std::lround(2.0 * xi[0])), py = static_cast<int>(std::lround(2.0 * xi[1]));
      const r_def surface_height = nodes[3 * py + px];
      for (int k = 0; k < nlayers; ++k) {
        const int dfk = fs.dofmap_host(cell, df) + k;
        const r_def eta = (chi_3_in(dfk) - 0.0) / (domain_depth - 0.0);  // z2eta_linear
        if (linear) {
          chi_3(dfk) = eta * domain_depth + (1.0 - eta) * surface_height;  // eta2z_linear
        } else {  // eta2z_smooth
          r_def eta_c = s.stretching_height / domain_depth;
          if (eta_c > 1.0) eta_c = 1.0;
          chi_3(dfk) = eta < eta_c ? eta * domain_depth + std::pow(1.0 - eta / eta_c, 2) * surface_height
                                   : eta * domain_depth;
        }
      }
    }
  }
  Kokkos::deep_copy(coords.chi[2].data(), chi_3);
}

}  // namespace gungho_model::ancil
