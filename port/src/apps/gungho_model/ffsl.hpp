// Flux-form semi-Lagrangian (FFSL) transport in LFRic's split form: ports of
// ffsl_control_alg_mod, ffsl_vert_alg_mod, ffsl_hori_alg_mod, the
// flux_precomputations_type the "3D unity" option uses, and their kernels.
// Work in progress: see FFSL_PLAN.md at the top of the repository.
#pragma once

#include <functional>
#include <array>
#include <memory>
#include <string>
#include <vector>

#include <Kokkos_Core.hpp>

#include "apps/gungho_model/gungho_model.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/log.hpp"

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
};

const FfslMeshConstants& get_ffsl_mesh_constants(Model& model);

// Port of face_from_face_selector: the idx-th face (1-based) a cell
// computes, W S E N = 0..3, E-W faces first.
KOKKOS_INLINE_FUNCTION int face_from_face_selector(const int idx, const int ew, const int ns) {
  const int ew_or_ns = (1 + (Kokkos::abs(ew) - idx >= 0 ? 1 : -1)) / 2;
  const int face = -1 + ew_or_ns * 2 * (idx - Kokkos::min(0, ew)) +
                   (1 - ew_or_ns) * (1 + 2 * (idx - Kokkos::abs(ew) - Kokkos::min(0, ns)));
  return face - 1;
}

// Port of rotated_panel_neighbour (panel_edge_support_mod): +-1 if the
// neighbouring panel in `direction` (W, S, E, N = 0..3) is rotated, else 0.
KOKKOS_INLINE_FUNCTION int rotated_panel_neighbour(const int panel_id, const int direction) {
  // panel_neighbour: W, S, E, N for panels 1..6
  const int nb[6][4] = {{4, 6, 2, 5}, {1, 6, 3, 5}, {6, 4, 5, 2}, {6, 1, 5, 3}, {4, 1, 2, 3}, {1, 4, 3, 2}};
  const int edge = 10 * panel_id + nb[panel_id - 1][direction];
  switch (edge) {
    case 41: case 32: case 16: case 25: case 64: case 53: return 1;
    case 14: case 23: case 61: case 52: case 46: case 35: return -1;
  }
  return 0;
}

// Fields on the prime (m = 0) or shifted (m = 1) mesh (ffsl.cpp).
std::shared_ptr<const lfric::FunctionSpace> mesh_fs(Model& model, int m, lfric::FsKind kind);
const lfric::Field& mesh_detj(Model& model, int m);     // get_detj_at_w3_r_tran (transport)
const lfric::Field& mesh_detj_fv(Model& model, int m);  // get_detj_at_w3_fv (the mass-matrix diagonal)
// get_rmultiplicity_fv for W2H: one over the number of cells sharing each face.
struct FfslTransport;
const lfric::Field& rmultiplicity_w2h(Model& model, int m);
// Debugging aid: with LFRIC_TRDUMP=<dir>, the owned values of a kernel call's fields, as
// <dir>/<key>_<call>_r<rank>_<in|out>_<name>.bin (doubles), to compare with Fortran kernel captures.
int trdump_call(const std::string& key);
void trdump(const std::string& key, int call, const char* tag, const char* name, const lfric::Field& f);
// end_of_consistent_step_alg for a Wtheta field after an unsplit method-of-lines step (flux on the shifted mesh).
void mol_end_of_consistent_step(FfslTransport& tc, const std::string& name, bool log_space, bool enforce_min,
                                lfric::r_def min_value, const lfric::Field& field_np1, const lfric::Field& mr_start,
                                const lfric::Field& flux);
// inject_wt_to_sh_w3_kernel: Wtheta values as the shifted mesh's W3 ones.
void wt_to_sh_w3(const lfric::Field& sh, const lfric::Field& wt);
// w3_to_w2_average_kernel for a W2H field (first halo row included).
void w3_to_w2_average(const lfric::Field& w2, const lfric::Field& w3, const lfric::Field& rmult);

// Port of watkins_code for one column: the vertical flux of the first V-H-V
// half step (fv, levels 0..nlayers), adjusted from half the total so that no
// intermediate Lipschitz number exceeds 0.9 where that can be avoided.
// w(face, k): the wind on face W S E N (0..3) or the bottom of level k (4);
// dj(k): the cell volume. Returns the column's maximum intermediate Lipschitz.
template <class Wind, class Detj, class Out>
KOKKOS_INLINE_FUNCTION lfric::r_def watkins_column(const int nlayers, const Wind& w, const Detj& dj,
                                                   const lfric::r_def dt, const Out& fv, int* failed = nullptr) {
  using lfric::r_def;

  constexpr r_def threshold = 0.9, tolerance = 1.0e-3;
  const int v1 = 0, v2 = 1, w3 = 0;
  const int W = face_W, S = face_S, E = face_E, N = face_N, B = 4;
  fv(v1) = 0.0;
  for (int k = 1; k <= nlayers - 1; ++k) fv(v1 + k) = 0.5 * w(B, k);
  fv(v1 + nlayers) = 0.0;
  r_def slack_km1 = 0.0;
  r_def lip_x_kp1 = dt * (w(E, 0) - w(W, 0)) / dj(0);
  r_def lip_y_kp1 = dt * (w(S, 0) - w(N, 0)) / dj(0);
  r_def lip_z_half_kp1 = dt * (fv(v2) - fv(v1)) / dj(0);
  r_def lip_hori_kp1 = Kokkos::max(Kokkos::max(lip_x_kp1, lip_y_kp1), lip_x_kp1 + lip_y_kp1);
  r_def lip_lim_kp1 = Kokkos::max(lip_z_half_kp1, lip_z_half_kp1 + lip_hori_kp1);
  r_def max_lip_init = lip_lim_kp1, max_lip_new = 0.0;
  r_def lip_hori = 0.0, lip_hori_km1 = 0.0, lip_lim_km1 = 0.0;
  for (int k = 0; k <= nlayers - 1; ++k) {
    if (k > 0) {
      lip_hori_km1 = lip_hori;
      const r_def lip_z_half_km1 = dt * (fv(v2 + k - 1) - fv(v1 + k - 1)) / dj(k - 1);
      lip_lim_km1 = Kokkos::max(lip_z_half_km1, lip_z_half_km1 + lip_hori_km1);
      slack_km1 = (threshold - lip_lim_km1) * dj(k - 1) / dt;
    }
    lip_hori = lip_hori_kp1;
    const r_def lip_z_half = dt * (fv(v2 + k) - fv(v1 + k)) / dj(k);
    const r_def lip_lim = Kokkos::max(lip_z_half, lip_z_half + lip_hori);
    if (k < nlayers - 1) {
      lip_x_kp1 = dt * (w(E, k + 1) - w(W, k + 1)) / dj(k + 1);
      lip_y_kp1 = dt * (w(S, k + 1) - w(N, k + 1)) / dj(k + 1);
      lip_z_half_kp1 = dt * (fv(v2 + k + 1) - fv(v1 + k + 1)) / dj(k + 1);
      lip_hori_kp1 = Kokkos::max(Kokkos::max(lip_x_kp1, lip_y_kp1), lip_x_kp1 + lip_y_kp1);
      lip_lim_kp1 = Kokkos::max(lip_z_half_kp1, lip_z_half_kp1 + lip_hori_kp1);
      max_lip_init = Kokkos::max(max_lip_init, lip_lim_kp1);
    }
    if (lip_lim > threshold) {
      const r_def excess = (lip_lim - threshold) * dj(k) / dt;
      if (slack_km1 > excess) {
        if (lip_lim_kp1 > threshold && k < nlayers - 1)
          fv(v1 + k) = fv(v1 + k) + (lip_lim - threshold) * dj(k) / dt +
                       0.5 * (slack_km1 - (lip_lim - threshold) * dj(k) / dt);
        else
          fv(v1 + k) = fv(v1 + k) + (lip_lim - threshold) * dj(k) / dt;
      } else {
        fv(v1 + k) = fv(v1 + k) + slack_km1;
        const r_def remainder = (lip_lim - threshold) * dj(k) / dt - slack_km1;
        if (k < nlayers - 1) fv(v2 + k) = fv(v2 + k) - remainder;
      }
      if (k > 0) {
        const r_def lip_z_half_km1 = dt * (fv(v2 + k - 1) - fv(v1 + k - 1)) / dj(k - 1);
        lip_lim_km1 = Kokkos::max(lip_z_half_km1, lip_z_half_km1 + lip_hori_km1);
        max_lip_new = Kokkos::max(max_lip_new, lip_lim_km1);
      }
    } else if (k > 0) {
      max_lip_new = Kokkos::max(max_lip_new, lip_lim_km1);
    }
  }
  {
    const int k = nlayers - 1;
    const r_def lip_z_half = dt * (fv(v2 + k) - fv(v1 + k)) / dj(k);
    const r_def lip_lim = Kokkos::max(lip_z_half, lip_z_half + lip_hori);
    max_lip_new = Kokkos::max(max_lip_new, lip_lim);
  }
  if (failed) *failed = max_lip_new > threshold + tolerance ? 1 : 0;
  if (max_lip_new > max_lip_init + tolerance && max_lip_new > threshold + tolerance) {
    fv(v1) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) fv(v1 + k) = 0.5 * w(B, k);
    fv(v1 + nlayers) = 0.0;
  }
  return Kokkos::min(max_lip_new, max_lip_init);
}

// --- split_transport_utils_mod --------------------------------------------
enum class Direction { h, v, d3 };
enum { splitting_none = 1, splitting_strang_vhv = 2, splitting_hv = 5 };
int get_num_split_steps(int splitting);
Direction get_splitting_direction(int splitting, int step);  // step 1-based
int get_splitting_fraction(int splitting, int step);
lfric::r_def get_splitting_factor(int splitting, int step);

// The horizontal and vertical (W2H, W2V) parts of a W2 field, split with the face selectors (split_w2_field_kernel).
void split_w2_field(Model& model, const lfric::Field& uv, const lfric::Field& w, const lfric::Field& uvw);

// Port of print_field_stats_alg's first line: "Field Min/max <name> = min max".
void print_field_min_max(const lfric::Field& f, const std::string& name, lfric::LogLevel level);
// mixing_alg with viscosity: theta and u += dt * mu * (second differences),
// tracer_viscosity_kernel and momentum_viscosity_kernel on cross stencils.
// consistent_wind_alg: the transporting wind with its vertical part made
// consistent with the transported height field (consistent_metric).
lfric::Field consistent_wind(Model& model, const lfric::Field& wind_n, const lfric::Field& wind_np1, Stepper stepper);
void apply_viscosity(Model& model, const lfric::Field& theta, const lfric::Field& u, lfric::r_def mu, lfric::r_def dt);
// print_field_stats_alg with a range: as print_field_min_max, and where the
// extremes are (level, height, latitude, longitude) when either leaves the
// range (Wtheta and W3 fields).
void print_field_stats(Model& model, const lfric::Field& f, const std::string& name, lfric::LogLevel level,
                       lfric::r_def printmin, lfric::r_def printmax);
// Port of lipschitz_diag_alg: log the Lipschitz numbers of the wind in each
// direction and through the split steps of the given splitting.
struct FfslTransport;
// Port of theta_transport_alg's moist source term (theta_moist_source).
// obtain_shifted_rho: a W3 density on the shifted mesh (apply_w3_to_sh_w3_code).
lfric::Field obtain_shifted_rho(Model& model, const lfric::Field& rho);
// Port of solver_moist_correction_alg.
void solver_moist_correction(Model& model, const std::array<lfric::Field, 6>& mr, const lfric::Field& rho_np1,
                             const lfric::Field& rho_star, const lfric::Field& dry_flux);
void theta_moist_source(FfslTransport& tc, const lfric::Field& theta, const std::array<lfric::Field, 6>& mr);
void lipschitz_diag(Model& model, int splitting, const lfric::Field& wind, lfric::r_def dt, lfric::LogLevel level);

// Integer data on the faces of the 2D mesh, ndata values per face (LFRic's
// multidata W2H integer fields).
using DepK = lfric::FieldT<int>;

// Port of flux_precomputations_type: the reference mass and flux of every
// split step, and the departure distances computed from them, built on
// first use (in the same order as the Fortran). "unity" is the 3D unity
// reference (a density of one); "tracer" the dry density, whose fluxes are
// given step by step (initialise_step) as the density is transported.
// Mesh index m: 0 the prime mesh, 1 the shifted mesh.
class FluxPrecomputations {
 public:
  bool is_initialised() const { return initialised_; }
  // reset_unity: each split step starts from a unit density (the cell
  // volume), not from the mass the previous steps left (wind_precomputations'
  // split FFSL precomputations).
  void initialise_unity(Model& model, int splitting, int num_substeps, const lfric::Field& flux,
                        bool reset_unity = false);
  // As initialise_unity, but with each split step's flux given (the Watkins
  // adjusted V-H-V fluxes).
  void initialise_unity_steps(Model& model, int splitting, int num_substeps, const std::vector<lfric::Field>& fluxes);
  void initialise_tracer(Model& model, int splitting, int num_substeps, const lfric::Field& ref_field,
                         int max_courant_num);
  // As initialise_tracer, with the whole step's flux given and split over the
  // steps (transport_controller%initialise_flux_precomputations).
  void initialise_tracer_flux(Model& model, int splitting, int num_substeps, const lfric::Field& ref_field,
                              const lfric::Field& flux);
  void initialise_step(int step, const lfric::Field& ref_flux);
  // The flux of the whole step: set at the dry field's last split step, or given.
  void set_total_ref_flux(const lfric::Field& flux);
  const lfric::Field& total_ref_flux() const { return total_ref_flux_; }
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
  bool reset_unity_ = false;
  std::string name_ = "unity";
  std::array<std::vector<Step>, 2> steps_;               // [mesh][num_steps]
  std::array<std::vector<lfric::Field>, 2> ref_masses_;  // [mesh][num_steps + 1]
  std::array<std::vector<lfric::Field>, 2> ref_fields_;  // [mesh][num_steps + 1]
  bool max_extent_computed_ = false;
  int max_extent_ = 0;
  lfric::Field total_ref_flux_;
};

// State of one call of gungho_transport_control with split FFSL transport
// (the parts of transport_controller_type this needs).
// The method-of-lines Courant numbers of wind_precomputations
// (compute_courant), computed on first use.
struct MolCourant {
  bool computed = false;
  lfric::r_def max_hori = 0.0, max_vert = 0.0, max_3d = 0.0;
};

struct FfslTransport {
  Model& model;
  // Set for unsplit method-of-lines transport: transports field index i (else split FFSL).
  std::function<void(const lfric::Field& np1, const lfric::Field& n, int i)> mol_transport;
  lfric::Field transporting_wind;
  lfric::r_def dt_substep = 0.0;
  int num_substeps = 1;
  int reference_splitting = splitting_strang_vhv;
  FluxPrecomputations unity;    // ffsl_precomputations
  FluxPrecomputations tracer;   // flux_precomputations: the dry density's fluxes
  MolCourant mol;               // for method-of-lines split steps
  bool cheap_update_step = false;  // a later outer iteration of the cheap update
  int outer = 0;                   // the semi-implicit outer iteration (0: not set)
  lfric::Field wind_n, wind_np1;   // the winds the transporting wind was made from (cheap update)
  // wind_precomputations' split_ffsl_precomputations (without ffsl_unity_3d):
  // per splitting fraction, unity precomputations of an H-V step with the
  // wind times that fraction of the step.
  std::array<FluxPrecomputations, 5> split_ffsl;
  FluxPrecomputations& get_split_ffsl_precomputations(int splitting, int step);
  // Vertical semi-Lagrangian weights (wind_precomputations' vert_*_coeff and
  // _index), per space (W3 0, Wtheta 1), order (linear 0, cubic Hermite 1)
  // and fraction of the step, built on first use.
  struct SlWeights {
    std::array<lfric::Field, 4> coef;          // on the transported field's space (linear: the first two)
    std::array<lfric::FieldT<int>, 4> index;   // 1-based levels within the column
  };
  // [space: W3, Wtheta, W2H][order: linear, cubic Hermite, cubic][splitting fraction]
  std::array<std::array<std::array<SlWeights, 5>, 3>, 3> sl_weights;
  std::array<std::array<std::array<bool, 5>, 3>, 3> sl_weights_built{};
  bool dep_extent_computed = false;
  int max_courant_num = 0;
  explicit FfslTransport(Model& m) : model(m) {}
  FluxPrecomputations& get_ffsl_precomputations();
  // Port of the Watkins part of transport_controller%initialise
  // (adjust_vhv_wind): builds the unity precomputations from adjusted fluxes.
  void initialise_watkins();
  FluxPrecomputations& get_flux_precomputations();
  // transport_controller%initialise_flux_precomputations: the tracer
  // precomputations from the given flux of the whole step.
  void initialise_flux_precomputations(const lfric::Field& ref_flux);
  lfric::Field ref_field;  // the density at the start of transport (ref_field_rtran)
  int get_dep_stencil_extent();
};

// One method-of-lines split step (mol_conservative_alg or mol_advective_alg
// with a horizontal or vertical direction; transport.cpp). For a conservative
// field the step's flux (times dt), on W2H or W2V, is returned in *flux.
void mol_split_step(FfslTransport& tc, int field_index, int splitting, int split_step, const lfric::Field& field_np1,
                    const lfric::Field& field_n, lfric::Field* flux);

// Port of transport_field_r_tran for scheme = split: transports field_n to
// field_np1 with the settings of transport field `field_index`.
void ffsl_split_transport_field(FfslTransport& tc, const lfric::Field& field_np1, const lfric::Field& field_n,
                                int field_index);

// hori_mass_matrix_solver_alg: solve for the horizontal part of a W2 field (vert_field_solve gives the vertical part).
void hori_mass_matrix_solver_alg(Model& model, const lfric::Field& field_solve, const lfric::Field& field,
                                 const lfric::Field* vert_field_solve);

}  // namespace gungho_model
