// Port of the LFRic gungho_model app: the nonlinear, compressible dynamical
// core (wind, density, potential temperature and Exner pressure) without
// physics.
//
// Ported so far (see README): the gravity-wave idealised test on the cubed
// sphere, dry, lowest-order elements, flat surface; no time stepping.
#pragma once

#include <array>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "driver/coordinates.hpp"
#include "infrastructure/config.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "science/fem_constants.hpp"
#include "science/idealised.hpp"
#include "science/mass_matrix_solver.hpp"

namespace gungho_model {

using lfric::r_def;

// The parts of the &transport namelist the port reads.
struct NamelistTransport {
  std::string max_vert_cfl_calc;  // 'dep_point' or 'uniform'
  r_def cfl_mol_3d_stab = 1.0;
  std::string runge_kutta_method;  // for the method-of-lines stages
  int fv_horizontal_order = 2, fv_vertical_order = 2;
  // Per transported field, in the order of field_names.
  std::vector<std::string> field_names;
  std::vector<int> scheme, splitting, equation_form, horizontal_monotone, vertical_monotone;
  std::vector<bool> log_space, reversible, enforce_min_value;
  bool oned_reconstruction = false;
  std::string operators, panel_edge_treatment, substep_transport, calculate_detj;

  int index_of(const std::string& name) const {
    for (std::size_t i = 0; i < field_names.size(); ++i)
      if (field_names[i] == name) return static_cast<int>(i);
    throw std::runtime_error("No transport settings for field '" + name + "'");
  }
};

// Namelist values the app uses beyond the common configuration.
struct Settings {
  // timestepping
  std::string method;  // 'no_timestepping', 'rk' or 'semi_implicit'
  std::string runge_kutta_method;
  r_def dt = 0.0;
  lfric::MassMatrixSolverSettings solver;  // &solver
  NamelistTransport transport;             // &transport
  std::string departure_vertical_method;   // &departure_points
  // formulation
  bool rotating = false, shallow = true, init_exner_bt = true;
  std::string eos_method, moisture_formulation;
  // idealised test and initial state
  std::string test, pressure_method, wind_profile;
  lfric::idealised::GravityWaveTest gw;
  // planet
  r_def gravity, cp, rd, p_zero, kappa, planet_radius;

  static Settings from_file(const std::string& path);
};

// Indices into the moisture factors (moist_dyn): they are all one when dry.
enum { gas_law = 0, total_mass = 1, water = 2, num_moist_factors = 3 };

// Indices into a bundle of the four prognostic fields.
enum { igh_u = 0, igh_t = 1, igh_d = 2, igh_p = 3, bundle_size = 4 };
using Bundle = std::array<lfric::Field, bundle_size>;

struct Model;

// Mesh-dependent fields the transport scheme needs, built on first use
// (ports of parts of transport_constants_mod and sci_geometric_constants_mod).
struct TransportConstants {
  lfric::Field detj_at_w3;        // cell volume factor: det J at W3 nodes
  lfric::Field detj_at_w2;        // det J at W2 nodes, averaged between the cells sharing a face
  lfric::Field detj_at_w2_above;  // as detj_at_w2, but vertical faces take the cell above
  lfric::Field detj_at_w2_below;  // ... or the cell below
  // Reconstruction weights of the method-of-lines scheme.
  Kokkos::View<r_def**> hori_w3_mol_coeffs;       // (cell, 4 faces x stencil cells)
  // Vertical weights, (cell, level x values per level): the "reversible" set
  // (two cells centred on a face) and the upwind-biased set (three cells).
  Kokkos::View<r_def**> rev_vert_w3_mol_coeffs, vert_w3_mol_coeffs;
  // W3 -> W2 operators projecting a Cartesian velocity component onto the wind.
  std::array<lfric::Operator, 3> project_to_w2;
  Kokkos::View<r_def**> hori_wt_mol_coeffs;       // as hori_w3, for fields on Wtheta
  Kokkos::View<r_def***> rev_vert_wt_mol_coeffs;  // (cell, level, point): vertical derivative weights
  lfric::Field mm_wtheta_lumped_inv;              // 1 / (row sums of the Wtheta mass matrix)
  lfric::Field mm_wtheta_diag;                    // diagonal of the Wtheta mass matrix
};

// Port of gungho_transport_control_alg: the increments to density, wind and
// potential temperature from advection by the wind over one step.
void gungho_transport_control_alg(Model& model, const Bundle& advection_inc, const Bundle& advected_fields);

// A time-stepping scheme (port of timestep_method_type).
class TimestepMethod {
 public:
  virtual ~TimestepMethod() = default;
  virtual void step(Model& model) = 0;
};

struct Model {
  lfric::Config config;
  Settings settings;
  lfric::FunctionSpaceCollection spaces;
  lfric::Meshes meshes;
  lfric::Coordinates coordinates;
  std::unique_ptr<lfric::FemConstants> constants;
  lfric::Field height_w3, height_wth;  // height above the surface at W3 and Wtheta nodes
  lfric::Field geopotential;           // at W3 nodes (dycore_constants)
  lfric::Operator coriolis;            // W2 -> W2, built on first use
  TransportConstants transport;
  std::unique_ptr<TimestepMethod> timestep_method;
  lfric::Field u, rho, theta, exner;   // prognostic fields
  std::array<lfric::Field, num_moist_factors> moist_dyn;

  std::shared_ptr<const lfric::FunctionSpace> fs(lfric::FsKind kind) {
    return spaces.get_fs(meshes.prime, 0, 0, kind);
  }
};

void initialise(const std::string& program_name, Model& model);
void step(const std::string& program_name, Model& model, int timestep);
void finalise(const std::string& program_name, Model& model);

}  // namespace gungho_model
