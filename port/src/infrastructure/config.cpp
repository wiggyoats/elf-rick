#include "infrastructure/config.hpp"

#include <stdexcept>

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
    else unsupported("extrusion method", m);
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
  c.logging.run_log_level = nml.get_string("logging", "run_log_level", "info");
  c.partitioning.partitioner = nml.get_string("partitioning", "partitioner", "cubedsphere");
  c.partitioning.generate_inner_halos = nml.get_logical("partitioning", "generate_inner_halos", false);

  c.planet.scaling_factor = nml.get_real("planet", "scaling_factor");
  c.planet.scaled_radius = c.extrusion.planet_radius / c.planet.scaling_factor;

  c.time.timestep_start = nml.get_int("time", "timestep_start");
  c.time.timestep_end = nml.get_int("time", "timestep_end");
  return c;
}

}  // namespace lfric
