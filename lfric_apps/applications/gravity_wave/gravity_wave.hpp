// Port of the LFRic gravity_wave app: linear gravity waves on the sphere with
// a semi-implicit time step. Each step solves a mixed system for wind,
// pressure and buoyancy increments with a Krylov solver, preconditioned by
// eliminating to a pressure (Helmholtz) equation that is solved in turn.
//
// As in LFRic, the model state is held in 64 bits and the solvers work in
// r_solver precision (32 bits by default).
//
// Ported: lowest-order elements, buoyancy in Wtheta, no initial wind; the
// pressure solve by BiCGStab or a single preconditioner application, with the
// preconditioner one of: none, the inverse W3 mass matrix ("diagonal"), a
// vertical solve ("tridiagonal"), or a multigrid V-cycle smoothed by that
// vertical solve ("multigrid").
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "components/driver/coordinates.hpp"
#include "infrastructure/config.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/namelist.hpp"
#include "infrastructure/operator.hpp"
#include "components/science/fem_constants.hpp"
#include "components/science/fem_kernels.hpp"
#include "components/science/solver.hpp"

namespace gravity_wave {

using lfric::r_def;

// Namelist values the app uses beyond the common configuration.
struct Settings {
  // physics
  r_def dt, alpha;
  r_def cs_square, bvf_square;
  r_def gravity, cp, rd, p_zero, kappa, scaling_factor;
  r_def surface_pressure, u0, pert_centre, pert_width_scaling;
  bool rotating, rehabilitate, l_multigrid;
  std::string b_space;
  // mass-matrix solver (projects the initial wind)
  std::string solver_method, solver_preconditioner;
  int solver_maximum_iterations;
  r_def solver_tolerance;
  bool solver_monitor_convergence, solver_fail_on_non_converged;
  // mixed (outer) solver
  std::string si_method, si_preconditioner;
  int si_maximum_iterations, mixed_gcrk;
  r_def si_tolerance;
  bool si_monitor_convergence, si_fail_on_non_converged;
  // pressure (inner) solver
  std::string helmholtz_method, helmholtz_preconditioner;
  int si_pressure_maximum_iterations;
  r_def si_pressure_tolerance;
  bool si_pressure_monitor_convergence, si_pressure_fail_on_non_converged;
  // multigrid (read only when l_multigrid is set)
  std::vector<std::string> chain_mesh_tags;  // finest first; the first is the prime mesh
  int multigrid_chain_nitems = 0, n_presmooth = 0, n_postsmooth = 0, n_coarsesmooth = 0;
  r_def smooth_relaxation = 0.0;

  static Settings from_file(const std::string& path);
};

using lfric::FemConstants;

struct Model;

// The time-stepping algorithm and its solvers (port of gravity_wave_alg_mod).
class Algorithm {
 public:
  Algorithm(Model& model);
  ~Algorithm();
  void step();

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

// A coarser mesh of the multigrid hierarchy and what is built on it.
struct CoarseLevel {
  lfric::Meshes meshes;
  lfric::Coordinates coordinates;
  std::unique_ptr<FemConstants> constants;
  lfric::MeshMap map_to_finer;  // this mesh's cells -> the cells of the next finer level
};

struct Model {
  lfric::Config config;
  Settings settings;
  lfric::FunctionSpaceCollection spaces;
  lfric::Meshes meshes;            // the prime mesh: multigrid level 0
  lfric::Coordinates coordinates;
  std::unique_ptr<FemConstants> constants;
  std::vector<std::unique_ptr<CoarseLevel>> coarse_levels;  // multigrid levels 1, 2, ...

  int n_levels() const { return 1 + static_cast<int>(coarse_levels.size()); }
  FemConstants& constants_at(int level) { return level == 0 ? *constants : *coarse_levels[level - 1]->constants; }
  lfric::Field wind, pressure, buoyancy;
  std::unique_ptr<Algorithm> algorithm;
};

void initialise(const std::string& program_name, Model& model);
void step(const std::string& program_name, Model& model, int timestep);
void finalise(const std::string& program_name, Model& model);

}  // namespace gravity_wave
