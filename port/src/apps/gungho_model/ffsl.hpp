// Flux-form semi-Lagrangian (FFSL) transport in LFRic's split form: ports of
// ffsl_control_alg_mod, ffsl_vert_alg_mod, ffsl_hori_alg_mod, the
// flux_precomputations_type the "3D unity" option uses, and their kernels.
// Work in progress: see FFSL_PLAN.md at the top of the repository.
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include <Kokkos_Core.hpp>

#include "apps/gungho_model/gungho_model.hpp"
#include "infrastructure/field.hpp"

namespace gungho_model {

// Faces of a lowest-order W2H cell, in LFRic's order (W, S, E, N) and the
// order panel_edge_dist is stored in (W, E, S, N).
enum { face_W = 0, face_S = 1, face_E = 2, face_N = 3 };
enum { ped_W = 0, ped_E = 1, ped_S = 2, ped_N = 3 };
inline constexpr int FAR_AWAY = 10000;

// Per-column integer constants of a horizontal mesh (one value per column,
// indexed by the 2D W3 dof of the column).
struct FfslMeshConstants {
  std::shared_ptr<const lfric::FunctionSpace> w3_2d, w2h_2d;
  // Which of a cell's faces it computes shared values on: 2 both, 1 the
  // first (W or S), -1 the second (E or N), 0 none (get_face_selector_ew/ns).
  Kokkos::View<int*> face_selector_ew, face_selector_ns;
  // Cells to the nearest panel edge in each direction, or -FAR_AWAY
  // (get_panel_edge_dist): W, E, S, N.
  std::array<Kokkos::View<int*>, 4> panel_edge_dist;
};

const FfslMeshConstants& get_ffsl_mesh_constants(Model& model);

// --- split_transport_utils_mod --------------------------------------------
enum class Direction { h, v, d3 };
enum { splitting_none = 1, splitting_strang_vhv = 2 };
int get_num_split_steps(int splitting);
Direction get_splitting_direction(int splitting, int step);  // step 1-based
int get_splitting_fraction(int splitting, int step);
lfric::r_def get_splitting_factor(int splitting, int step);

// Integer data on the faces of the 2D mesh, `ndata` values per face (LFRic's
// multidata W2H integer fields): index = 2D W2H dof * ndata + j.
struct DepK {
  Kokkos::View<int*> data;
  int ndata = 0;
  bool is_initialised() const { return ndata > 0; }
};

// Port of flux_precomputations_type: the reference mass and flux of every
// split step, and the departure distances computed from them, built on
// first use (in the same order as the Fortran). "unity" is the 3D unity
// reference (a density of one); "tracer" the dry density, whose fluxes are
// given step by step (initialise_step) as the density is transported.
// Mesh index m: 0 the prime mesh, 1 the shifted mesh.
class FluxPrecomputations {
 public:
  bool is_initialised() const { return initialised_; }
  void initialise_unity(Model& model, int splitting, int num_substeps, const lfric::Field& flux);
  // As initialise_unity, but with each split step's flux given (the Watkins
  // adjusted V-H-V fluxes).
  void initialise_unity_steps(Model& model, int splitting, int num_substeps, const std::vector<lfric::Field>& fluxes);
  void initialise_tracer(Model& model, int splitting, int num_substeps, const lfric::Field& ref_field,
                         int max_courant_num);
  void initialise_step(int step, const lfric::Field& ref_flux);
  bool check_all_reference_field();
  const lfric::Field& ref_field(int step, int m = 0);
  const lfric::Field& ref_mass(int step, int m = 0);
  const lfric::Field& ref_flux(int step, int m = 0);
  const lfric::Field& ref_mass_x(int step, int m = 0);
  const lfric::Field& ref_mass_y(int step, int m = 0);
  const lfric::Field& dep_dist(int step, bool outer = false, int m = 0);
  const lfric::Field& frac_flux(int step, bool outer = false, int m = 0);
  const DepK& dep_lowest_k(int step, bool outer = false, int m = 0);
  const DepK& dep_highest_k(int step, bool outer = false, int m = 0);
  int dep_stencil_extent(int step, bool outer = false, int m = 0);
  int max_stencil_extent() const;
  void log_courant();

 private:
  struct Step {
    lfric::Field ref_flux, ref_mass_x, ref_mass_y;
    lfric::Field dep_dist, frac_flux, dep_dist_outer, frac_flux_outer;
    DepK dep_lowest_k, dep_highest_k, dep_lowest_k_outer, dep_highest_k_outer;
    bool extent_computed = false, extent_computed_outer = false;
    int extent = 0, extent_outer = 0;
  };
  int step_index(int step) const { return (step - 1) % num_steps_; }
  void reset(Model& model, int splitting, int num_substeps, int num_steps, const std::string& name);
  void compute_ref_mass_x_and_y(int step, int m);
  void compute_dep_dist_inner(int step, int m);
  void compute_dep_dist_outer(int step, int m);

  Model* model_ = nullptr;
  bool initialised_ = false;
  int splitting_ = 0, num_substeps_ = 1, num_steps_ = 0;
  std::string name_ = "unity";
  std::array<std::vector<Step>, 2> steps_;               // [mesh][num_steps]
  std::array<std::vector<lfric::Field>, 2> ref_masses_;  // [mesh][num_steps + 1]
  std::array<std::vector<lfric::Field>, 2> ref_fields_;  // [mesh][num_steps + 1]
  bool max_extent_computed_ = false;
  int max_extent_ = 0;
};

// State of one call of gungho_transport_control with split FFSL transport
// (the parts of transport_controller_type this needs).
struct FfslTransport {
  Model& model;
  lfric::Field transporting_wind;
  lfric::r_def dt_substep = 0.0;
  int num_substeps = 1;
  int reference_splitting = splitting_strang_vhv;
  FluxPrecomputations unity;    // ffsl_precomputations
  FluxPrecomputations tracer;   // flux_precomputations: the dry density's fluxes
  bool dep_extent_computed = false;
  int max_courant_num = 0;
  explicit FfslTransport(Model& m) : model(m) {}
  FluxPrecomputations& get_ffsl_precomputations();
  // Port of the Watkins part of transport_controller%initialise
  // (adjust_vhv_wind): builds the unity precomputations from adjusted fluxes.
  void initialise_watkins();
  FluxPrecomputations& get_flux_precomputations();
  lfric::Field ref_field;  // the density at the start of transport (ref_field_rtran)
  int get_dep_stencil_extent();
};

// Port of transport_field_r_tran for scheme = split: transports field_n to
// field_np1 with the settings of transport field `field_index`.
void ffsl_split_transport_field(FfslTransport& tc, const lfric::Field& field_np1, const lfric::Field& field_n,
                                int field_index);

}  // namespace gungho_model
