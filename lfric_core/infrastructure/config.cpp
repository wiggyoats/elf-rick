#include "infrastructure/config.hpp"
#include "infrastructure/um_levels.hpp"

#include <stdexcept>

#include "infrastructure/mesh.hpp"
#include "infrastructure/namelist.hpp"

namespace lfric {
namespace {

[[noreturn]] void unsupported(const std::string& what, const std::string& value) {
  throw std::runtime_error("Pilot port does not support " + what + " = '" + value + "'");
}

}  // namespace

Config Config::from_file(const std::string& path) {
  const NamelistFile nml(path);
  Config c{};

  c.base_mesh.file_prefix = nml.get_string("base_mesh", "file_prefix");
  c.base_mesh.prime_mesh_name = nml.get_string("base_mesh", "prime_mesh_name");
  c.base_mesh.prepartitioned = nml.get_logical("base_mesh", "prepartitioned", false);
  {
    const auto g = nml.get_string("base_mesh", "geometry");
    if (g == "spherical") c.base_mesh.geometry = Geometry::Spherical;
    else if (g == "planar") c.base_mesh.geometry = Geometry::Planar;
    else unsupported("geometry", g);
    const auto t = nml.get_string("base_mesh", "topology");
    if (t == "fully_periodic") c.base_mesh.topology = Topology::Periodic;
    else if (t == "channel") c.base_mesh.topology = Topology::Channel;
    else if (t == "non_periodic") c.base_mesh.topology = Topology::NonPeriodic;
    else unsupported("topology", t);
  }

  {
    const auto m = nml.get_string("extrusion", "method");
    if (m == "uniform") c.extrusion.method = ExtrusionMethod::Uniform;
    else if (m == "dcmip") c.extrusion.method = ExtrusionMethod::Dcmip;
    else if (int levels = 0; um_levels::table(m, levels)) {
      c.extrusion.method = ExtrusionMethod::Um;
      c.extrusion.um_method = m;
    }
    else if (m == "specified_values") {
      c.extrusion.method = ExtrusionMethod::SpecifiedValues;
      specified_eta_values() = nml.get_real_list("extrusion", "eta_values");
    } else unsupported("extrusion method", m);
  }
  c.extrusion.domain_height = nml.get_real("extrusion", "domain_height");
  c.extrusion.planet_radius = nml.get_real("extrusion", "planet_radius");
  c.extrusion.number_of_layers = nml.get_int("extrusion", "number_of_layers");

  c.finite_element.element_order_h = nml.get_int("finite_element", "element_order_h");
  c.finite_element.element_order_v = nml.get_int("finite_element", "element_order_v");
  c.finite_element.coord_order = nml.get_int("finite_element", "coord_order");
  c.finite_element.coord_order_nonprime =
      std::stoi(nml.get_string("finite_element", "coord_order_nonprime", std::to_string(c.finite_element.coord_order)));
  {
    const auto s = nml.get_string("finite_element", "coord_space");
    if (s == "Wchi") c.finite_element.coord_space = CoordSpace::Wchi;
    else if (s == "Wtheta") c.finite_element.coord_space = CoordSpace::Wtheta;
    else if (s == "W0") c.finite_element.coord_space = CoordSpace::W0;
    else unsupported("coord_space", s);
    const auto y = nml.get_string("finite_element", "coord_system");
    if (y == "xyz") c.finite_element.coord_system = CoordSystem::XYZ;
    else if (y == "native") c.finite_element.coord_system = CoordSystem::Native;
    else unsupported("coord_system", y);
  }

  c.io.write_diag = nml.get_logical("io", "write_diag", false);
  c.io.use_xios_io = nml.get_logical("io", "use_xios_io", false);
  c.io.write_initial = nml.get_logical("io", "write_initial", false);
  c.io.diag_always_on_sampling = nml.get_logical("io", "diag_always_on_sampling", false);
  c.io.diagnostic_frequency = (nml.raw("io", "diagnostic_frequency") ? nml.get_int("io", "diagnostic_frequency") : 1);
  c.io.file_convention = nml.get_string("io", "file_convention", "UGRID");
  if (nml.raw("io", "diag_active_files")) c.io.diag_active_files = nml.get_string_list("io", "diag_active_files");
  c.io.checkpoint_read = nml.get_logical("io", "checkpoint_read", false);
  c.io.checkpoint_write = nml.get_logical("io", "checkpoint_write", false);
  c.io.end_of_run_checkpoint = nml.get_logical("io", "end_of_run_checkpoint", false);
  if (nml.raw("io", "checkpoint_times")) c.io.checkpoint_times = nml.get_real_list("io", "checkpoint_times");
  c.io.checkpoint_stem_name = nml.get_string("files", "checkpoint_stem_name", "");
  c.logging.run_log_level = nml.get_string("logging", "run_log_level", "info");
  c.partitioning.partitioner = nml.get_string("partitioning", "partitioner", "cubedsphere");
  c.partitioning.panel_decomposition = nml.get_string("partitioning", "panel_decomposition", "auto");
  if (c.partitioning.panel_decomposition != "auto" && c.partitioning.panel_decomposition != "row" &&
      c.partitioning.panel_decomposition != "auto_nonuniform")
    throw std::runtime_error("Pilot port does not support panel_decomposition = '" + c.partitioning.panel_decomposition + "'");
  c.partitioning.generate_inner_halos = nml.get_logical("partitioning", "generate_inner_halos", false);

  c.planet.scaling_factor = nml.get_real("planet", "scaling_factor");
  c.planet.scaled_radius = c.extrusion.planet_radius / c.planet.scaling_factor;

  c.time.timestep_start = nml.get_int("time", "timestep_start");
  c.time.timestep_end = nml.get_int("time", "timestep_end");
  c.time.calendar = nml.get_string("time", "calendar", "timestep");
  c.time.calendar_origin = nml.get_string("time", "calendar_origin", "");
  c.time.calendar_start = nml.get_string("time", "calendar_start", "");
  c.time.calendar_type = nml.get_string("time", "calendar_type", "gregorian");
  return c;
}

}  // namespace lfric
