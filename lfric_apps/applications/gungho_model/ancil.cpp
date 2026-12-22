// Ancillary files: see ancil.hpp.
#include "applications/gungho_model/ancil.hpp"

#include <netcdf.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "support/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "components/lfric-xios/output.hpp"
#include "applications/gungho_model/time_axis.hpp"
#include "components/science/builtins.hpp"
#include "components/science/intergrid.hpp"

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
  // (coarse_ozone_ancil and coarse_aerosol_ancil: both or neither, read_aerosol_mesh)
  if (s.aerosol_mesh.ancil && (key == "ozone_ancil_path" || key == "aerosols_ancil_path")) return s.aerosol_mesh.directory + "/" + it->second + ".nc";
  // (gungho_setup_io takes these three as they are when they are absolute)
  if (it->second[0] == '/' && (key == "sst_ancil_path" || key == "sea_ice_ancil_path" || key == "snow_analysis_ancil_path"))
    return it->second + ".nc";
  return ((key.rfind("easy_", 0) == 0 || key == "cloud_drop_no_conc_ancil_path") ? s.ancil.easy_directory : s.ancil.directory) + "/" + it->second + ".nc";
}

namespace {
// <ancil_directory>/<path> of a &files key, as gungho_setup_io writes ancil_fname (no .nc)
std::string file_stem(const Settings& s, const std::string& key) {
  std::string p = file_path(s, key);
  return p.substr(0, p.size() - 3);
}
}  // namespace

bool int_flux_from_file(const NamelistFile& nml) {
  return nml.get_string("specified_surface", "surf_temp_forcing", "none") == "int_flux" &&
         nml.get_string("specified_surface", "internal_flux_method", "uniform") == "non_uniform";
}

void add_ancil_read_files(const Model& model, const NamelistFile& nml, std::vector<io::XiosSetup::ReadFile>& files) {
  const Settings& s = model.settings;
  const auto add = [&](const std::string& id, const std::string& key) { files.push_back({id, file_stem(s, key), -999, "", false}); };
  const std::string glomap = nml.get_string("aerosol", "glomap_mode", "off");
  const std::string chem_scheme = nml.get_string("chemistry", "chem_scheme", "none");
  const bool cold_start = s.start_dump.on && !model.config.io.checkpoint_read;
  // (ancil_option fixed or updating)
  if (s.ancil.on) {
    if (nml.get_logical("jules_surface", "l_urban2t", false)) throw std::runtime_error("ancillaries: l_urban2t is not ported");
    // the static ancillaries, on a cold start from a dump
    if (cold_start) {
      add("orography_subgrid_ancil", "orography_subgrid_ancil_path");
      add("land_area_ancil", "land_area_ancil_path");
      add("surface_frac_ancil", "surface_frac_ancil_path");
      add("soil_ancil", "soil_ancil_path");
      if (nml.get_logical("jules_surface", "l_vary_z0m_soil", false)) add("soil_rough_ancil", "soil_rough_ancil_path");
      add("hydtop_ancil", "hydtop_ancil_path");
      if (glomap == "dust_and_clim" || glomap == "ukca") add("soil_dust_ancil", "soil_dust_ancil_path");
    }
    // the time-varying ones, on a new run or when updating
    if (s.ancil.updating || !model.config.io.checkpoint_read) {
      if (nml.get_string("initialization", "snow_source", "start_dump") == "surf")
        add("snow_analysis_ancil", "snow_analysis_ancil_path");
      if (nml.get_string("initialization", "sst_source", "ancillary") != "start_dump") add("sst_ancil", "sst_ancil_path");
      if (nml.get_string("initialization", "sea_ice_source", "ancillary") != "start_dump") add("sea_ice_ancil", "sea_ice_ancil_path");
      add("plant_func_ancil", "plant_func_ancil_path");
      if (nml.get_logical("jules_radiation", "l_sea_alb_var_chl", false)) add("sea_ancil", "sea_ancil_path");
      if (nml.get_logical("jules_radiation", "l_albedo_obs", false)) {
        add("albedo_vis_ancil", "albedo_vis_ancil_path");
        add("albedo_nir_ancil", "albedo_nir_ancil_path");
      }
      add("ozone_ancil", "ozone_ancil_path");
      if (nml.get_logical("aerosol", "murk_prognostic", false)) add("emiss_murk_ancil", "emiss_murk_ancil_path");
      if (glomap == "dust_and_clim" || glomap == "climatology") {
        add("aerosols_ancil", "aerosols_ancil_path");
      }
    }
  }
  // the gases of ancil_option 'idealised', and the internal flux
  if (s.ancil.idealised) add("gas_mmr_ancil", "gas_mmr_ancil_path");
  if (int_flux_from_file(nml)) add("int_flux_ancil", "internal_flux_ancil_path");
  // the chemistry emissions
  if ((chem_scheme == "strattrop" || chem_scheme == "strat_test") && s.ancil.updating)
    for (const char* e : {"c2h6", "c3h8", "c5h8", "ch4", "co", "hcho", "me2co", "mecho", "nh3", "no", "meoh", "no_aircrft"})
      add(std::string("emiss_") + e + "_ancil", std::string("emiss_") + e + "_ancil_path");
  // the UKCA aerosol emissions
  if (glomap == "ukca" && s.ancil.updating) {
    const std::string emissions = nml.get_string("aerosol", "emissions", "GC3");
    if (emissions != "GC5" && emissions != "GC3") throw std::runtime_error("ancillaries: aerosol emissions other than GC3 and GC5 are not ported");
    const bool gc3 = emissions == "GC3";
    add("emiss_bc_biofuel_ancil", "emiss_bc_biofuel_ancil_path");
    add("emiss_bc_fossil_ancil", "emiss_bc_fossil_ancil_path");
    if (gc3) {
      add("emiss_bc_biomass_ancil", "emiss_bc_biomass_ancil_path");
    } else {
      add("emiss_bc_biomass_hi_ancil", "emiss_bc_biomass_hi_ancil_path");
      add("emiss_bc_biomass_lo_ancil", "emiss_bc_biomass_lo_ancil_path");
    }
    add("emiss_dms_land_ancil", "emiss_dms_land_ancil_path");
    add("dms_conc_ocean_ancil", "dms_conc_ocean_ancil_path");
    add("emiss_monoterp_ancil", "emiss_monoterp_ancil_path");
    add("emiss_om_biofuel_ancil", "emiss_om_biofuel_ancil_path");
    add("emiss_om_fossil_ancil", "emiss_om_fossil_ancil_path");
    if (gc3) {
      add("emiss_om_biomass_ancil", "emiss_om_biomass_ancil_path");
    } else {
      add("emiss_om_biomass_hi_ancil", "emiss_om_biomass_hi_ancil_path");
      add("emiss_om_biomass_lo_ancil", "emiss_om_biomass_lo_ancil_path");
    }
    add("emiss_so2_low_ancil", "emiss_so2_low_ancil_path");
    if (gc3) add("emiss_so2_high_ancil", "emiss_so2_high_ancil_path");
    // (the single-time file is read on a cold start only)
    if (cold_start) add("emiss_so2_nat_ancil", "emiss_so2_nat_ancil_path");
    if (chem_scheme == "offline_ox")
      for (const char* o : {"h2o2_limit", "ho2", "no3", "o3", "oh"}) add(std::string(o) + "_ancil", std::string(o) + "_ancil_path");
  }
  // EasyAerosol
  if (s.ancil.updating) {
    if (nml.get_logical("aerosol", "easyaerosol_cdnc", false)) add("cloud_drop_no_conc_ancil", "cloud_drop_no_conc_ancil_path");
    for (const char* sw_lw : {"sw", "lw"}) {
      if (!nml.get_logical("aerosol", (std::string("easyaerosol_") + sw_lw).c_str(), false)) continue;
      for (const char* q : {"asymmetry", "absorption", "extinction"}) {
        const std::string id = std::string("easy_") + q + "_" + sw_lw + "_ancil";
        add(id, id + "_path");
      }
    }
  }
  if (s.orog_init_option == "ancil") {
    if (nml.get_logical("initialization", "coarse_orography_ancil", false))
      throw std::runtime_error("ancillaries: coarse_orography_ancil is not ported");
    add("orography_mean_ancil", "orography_mean_ancil_path");
  }
}

void add_time_dimensions(const Model& model, const NamelistFile& nml, std::vector<std::pair<std::string, int>>& dims) {
  const Settings& s = model.settings;
  // get_ancil_dim: the length of the file's time variable (read_time_dim); a file not given has none
  const auto dim = [](const std::string& dir, const std::string& file) {
    if (file.empty()) return 0;
    const std::string path = (file[0] == '/' ? file : dir + "/" + file) + ".nc";
    return static_cast<int>(read_time_data(path).size());
  };
  int t = 0;
  const std::string lbc_option = nml.get_string("initialization", "lbc_option", "none");
  if (lbc_option == "gungho_file" || lbc_option == "um2lfric_file")
    t = dim(nml.get_string("files", "lbc_directory", ""), nml.get_string("files", "lbc_filename", ""));
  if (t != 0) dims.push_back({"lbc_axis", t});
  t = 0;
  if (s.ancil.on) t = dim(s.ancil.directory, nml.get_string("files", "sst_ancil_path", ""));
  if (t != 0) dims.push_back({"reynolds_timeseries", t});
  t = 0;
  if (nml.get_string("aerosol", "glomap_mode", "off") == "ukca" && s.ancil.updating) {
    for (const char* key : {"emiss_bc_biofuel_ancil_path", "emiss_bc_fossil_ancil_path", "emiss_bc_biomass_ancil_path",
                            "emiss_bc_biomass_hi_ancil_path", "emiss_bc_biomass_lo_ancil_path", "emiss_om_biofuel_ancil_path",
                            "emiss_om_fossil_ancil_path", "emiss_om_biomass_ancil_path", "emiss_om_biomass_hi_ancil_path",
                            "emiss_om_biomass_lo_ancil_path", "emiss_so2_low_ancil_path", "emiss_so2_high_ancil_path"}) {
      const std::string file = nml.get_string("files", key, "");
      if (file.empty()) continue;
      t = dim(s.ancil.directory, file);
      break;
    }
  }
  if (t != 0) dims.push_back({"emiss_axis", t});
  t = 0;
  if (nml.get_string("external_forcing", "theta_forcing", "none") == "nudging" ||
      nml.get_string("external_forcing", "wind_forcing", "none") == "nudging")
    t = dim(nml.get_string("files", "nudging_directory", ""), nml.get_string("files", "nudging_filename", ""));
  if (t != 0) dims.push_back({"nudging_time_axis", t});
}

namespace {

// surface_altitude_alg for the W3 surface altitude sa.w3 (in `fs`, on the 2D mesh `twod`), then assign_orography_field's halo clean-up:
// fills sa.w0_nodes.
void surface_altitude_w0(Model& model, const std::shared_ptr<const FunctionSpace>& fs, const std::shared_ptr<const Mesh>& twod, SurfaceAltitude& sa) {
  // (surface_altitude_alg's kernel reads the W3 field in the cells to halo depth 1: the PSy layer's exchange)
  sa.w3.halo_exchange(1);

  // surface_altitude_alg: W0 (order 1) of the 2D mesh, zero, multiplicity (cells to halo depth 1), then each cell adds
  // its W3 value over the multiplicity to every node of W0 it holds, in cell order.
  const Mesh& mesh = *twod;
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
    const auto w0_fs = model.spaces.get_fs(twod, 1, 0, FsKind::W0);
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
}

}  // namespace

SurfaceAltitude read_surface_altitude(Model& model) {
  // (assign_orography takes the coordinates of order 1 at the W0 field's corner nodes: the coarser meshes' always are)
  if ((model.config.finite_element.coord_order != 2 && model.config.finite_element.coord_order != 1) || model.settings.orography_order != 2)
    throw std::runtime_error("gungho_model port: orography from a file is ported for coord_order 1 and 2 and orography_order 2");
  const auto fs = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W3);
  log_event("Initialise surface altitude: Read surface altitude from ancil.");
  SurfaceAltitude sa;
  // init_altitude: the field surface_altitude of orography_mean_ancil, or of the start dump (read_field_generic: the owned cells, halos dirty)
  if (!model.output) throw std::runtime_error("ancillary: reading the orography needs XIOS (use_xios_io)");
  sa.w3 = Field(fs, "surface_altitude");
  model.output->read_field("surface_altitude", sa.w3);
  surface_altitude_w0(model, fs, model.meshes.twod, sa);
  // log_field_minmax: the global minimum and maximum over the dofs of the owned cells (W3: one per cell; W0: the nodes, which
  // are complete there: every cell of an owned cell's vertices lies within the halo of depth 1; a dof shared by cells of several
  // ranks is counted more than once, which a minimum and maximum do not mind).
  const auto w3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), sa.w3.data());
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

SurfaceAltitude map_surface_altitude(Model& model, const SurfaceAltitude& fine, const MeshLevel& level) {
  return map_surface_altitude(model, fine, level.meshes, level.map_to_finer);
}

std::vector<SurfaceAltitude> map_surface_altitude_to_chain(Model& model, const SurfaceAltitude& prime) {
  const std::size_t n = model.coarse_levels.size();
  std::vector<SurfaceAltitude> out(n);
  if (n == 0) return out;
  const NamelistFile nml(model.config_path);
  if (nml.get_logical("orography", "w0_multigrid_mapping", false))
    throw std::runtime_error("gungho_model port: w0_multigrid_mapping is not ported with orography from the ancillary");
  if (nml.get_logical("formulation", "use_multires_coupling", false) &&
      nml.get_string("multires_coupling", "orography_mesh_name", model.config.base_mesh.prime_mesh_name) != model.config.base_mesh.prime_mesh_name)
    throw std::runtime_error("gungho_model port: an orography mesh other than the prime mesh is not ported");
  if (model.config.base_mesh.prepartitioned)
    throw std::runtime_error("gungho_model port: orography from the ancillary with a multigrid chain is not ported for partitioned mesh files");
  int ncid = 0;
  const std::string mesh_file = model.config.base_mesh.file_prefix + ".nc";
  if (nc_open(mesh_file.c_str(), NC_NOWRITE, &ncid) != NC_NOERR) throw std::runtime_error("cannot open " + mesh_file);
  const auto mesh = [&](const std::size_t i) -> const Mesh& { return i == 0 ? *model.meshes.prime : *model.coarse_levels[i - 1]->meshes.prime; };
  const auto has_map = [&](const std::string& from, const std::string& to) {  // query_mesh_map
    int varid = 0;
    return nc_inq_varid(ncid, (from + "_" + to + "_map").c_str(), &varid) == NC_NOERR;
  };
  // create_map_list: mesh 0 is the prime mesh; from each mesh reached, in the order reached, to every mesh not yet reached
  std::vector<bool> reached(n + 1, false);
  reached[0] = true;
  std::vector<std::size_t> order = {0};
  for (std::size_t next = 0; next < order.size(); ++next) {
    const std::size_t i = order[next];
    for (std::size_t j = 1; j <= n; ++j) {
      if (reached[j] || !has_map(mesh(j).local_mesh().name, mesh(i).local_mesh().name)) continue;
      // (map_scalar_intermesh would prolong to a finer mesh: a chain runs from fine to coarse, so its maps do not need it)
      if (mesh(i).local_mesh().ncells_global <= mesh(j).local_mesh().ncells_global)
        throw std::runtime_error("gungho_model port: the surface altitude of the multigrid mesh " + mesh(j).local_mesh().name +
                                 " would come from a coarser mesh: not ported");
      const MeshMap map = init_mesh_map(model.config, mesh(j), mesh(i));
      out[j - 1] = map_surface_altitude(model, i == 0 ? prime : out[i - 1], model.coarse_levels[j - 1]->meshes, map);
      reached[j] = true;
      order.push_back(j);
    }
  }
  nc_close(ncid);
  for (std::size_t j = 1; j <= n; ++j)
    if (!reached[j]) throw std::runtime_error("Mesh " + mesh(j).local_mesh().name + " will not have orography assigned to it. Check that mesh maps are correct");
  return out;
}

SurfaceAltitude map_surface_altitude(Model& model, const SurfaceAltitude& fine, const Meshes& to, const MeshMap& map) {
  // setup_orography_alg: the surface altitude of the prime mesh mapped to another mesh (map_scalar_intermesh: a restriction to a mesh with
  // fewer cells), then surface_altitude_alg there
  const auto fs = model.spaces.get_fs(to.twod, 0, 0, FsKind::W3);
  SurfaceAltitude sa;
  sa.w3 = Field(fs, "surface_altitude");
  ops::restrict_scalar_unweighted(sa.w3, fine.w3, map);
  surface_altitude_w0(model, fs, to.twod, sa);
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
