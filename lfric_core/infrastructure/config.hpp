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
enum class ExtrusionMethod { Uniform, Dcmip, Um, SpecifiedValues };  // Um: a UM level set (extrusion.um_method)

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
    std::string um_method;  // ExtrusionMethod::Um: the namelist method name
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
    // Checkpoints (&io and &files): the model writes one file at each checkpoint time (and at the end of the run with
    // end_of_run_checkpoint) and, with checkpoint_read, starts from the file of the step before its first one.
    bool checkpoint_read = false, checkpoint_write = false, end_of_run_checkpoint = true;
    std::vector<double> checkpoint_times;  // seconds
    std::string checkpoint_stem_name;      // &files
  } io;

  struct Logging {
    std::string run_log_level;
  } logging;

  struct Partitioning {
    std::string partitioner;
    std::string panel_decomposition;  // 'auto', 'row' or 'auto_nonuniform'
    bool generate_inner_halos;
    // The names of the run's meshes in the mesh file when there are several (a multigrid chain, the multi-resolution coupling), set by
    // the application: their partitions then line up (init_mesh's check_partitions). Empty: each mesh is partitioned by itself.
    std::vector<std::string> mapped_meshes;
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
