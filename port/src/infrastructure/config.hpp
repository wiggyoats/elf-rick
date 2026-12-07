// Typed configuration, standing in for the config_type that LFRic generates
// from Rose metadata. Only the namelists simple_diffusion reads are here.
#pragma once

#include <string>
#include <vector>

#include "infrastructure/constants.hpp"

namespace lfric {

enum class Geometry { Spherical, Planar };
enum class Topology { Periodic, Channel, NonPeriodic };
enum class CoordSystem { XYZ, Native };
enum class CoordSpace { W0, Wchi, Wtheta };
enum class ExtrusionMethod { Uniform, Dcmip, UmL70_50t_20s_80km, UmL70_61t_9s_40km, UmL85_50t_35s_85km, SpecifiedValues };

struct Config {
  struct BaseMesh {
    std::string file_prefix;
    std::string prime_mesh_name;
    Geometry geometry;
    Topology topology;
    bool prepartitioned;
  } base_mesh;

  struct Extrusion {
    ExtrusionMethod method;
    r_def domain_height;
    r_def planet_radius;
    int number_of_layers;
  } extrusion;

  struct FiniteElement {
    int element_order_h;
    int element_order_v;
    int coord_order;
    int coord_order_nonprime;  // for meshes other than the prime one (multigrid levels)
    CoordSpace coord_space;
    CoordSystem coord_system;
  } finite_element;

  struct Io {
    bool write_diag;
    bool use_xios_io = false, write_initial = false, diag_always_on_sampling = false;
    int diagnostic_frequency = 1;
    std::string file_convention = "UGRID";
    std::vector<std::string> diag_active_files;
  } io;

  struct Logging {
    std::string run_log_level;
  } logging;

  struct Partitioning {
    std::string partitioner;
    std::string panel_decomposition;  // 'auto' or 'row'
    bool generate_inner_halos;
  } partitioning;

  struct Planet {
    r_def scaling_factor;
    r_def scaled_radius;  // derived: planet_radius / scaling_factor
  } planet;

  struct Time {
    int timestep_start;
    int timestep_end;
    std::string calendar, calendar_origin, calendar_start, calendar_type;
  } time;

  static Config from_file(const std::string& path);
};

}  // namespace lfric
