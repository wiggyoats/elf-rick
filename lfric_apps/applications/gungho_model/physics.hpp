// The generic (non-UM) physics of gungho_model: ports of slow_physics_alg,
// fast_physics_alg (the 'evap_condense' cloud scheme), calc_phys_predictors_alg
// and map_physics_fields_alg, for the options the Met Office's
// moist_baroclinic_orog test uses (use_physics with every scheme off except
// cloud='evap_condense' at the fast placement).
#pragma once

#include <array>
#include <memory>

#include "support/device_libm.hpp"
#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

struct SmagGeometry;  // smagorinsky.cpp
struct WindMaps;      // column_physics.cpp

// The derived fields physics reads or prints (LFRic's derived_fields).
struct PhysicsFields {
  lfric::Field exner_in_wth;                  // exner sampled to Wtheta
  lfric::Field theta_star, u_star;            // predictors of theta and u
  lfric::Field u_in_w3, v_in_w3, w_in_w3;     // wind components at cell centres
  lfric::Field u_in_w2h, v_in_w2h, w_in_wth;  // split_wind
  lfric::Field u_physics;                     // the wind divided by the face areas
  lfric::Field da_at_w2, w2_rmultiplicity;    // face areas; one over the cells sharing each face
  lfric::Field rho_in_wth;                    // rho sampled to Wtheta (with Smagorinsky mixing)
  lfric::Field shear, visc_h, visc_m;         // Smagorinsky's shear and diffusion coefficients (Wtheta)
  std::shared_ptr<SmagGeometry> smag_geometry;  // the geometry Smagorinsky mixing reads, built on first use
  std::shared_ptr<WindMaps> wind_maps;          // set_wind's projection operators, built on first use
  lfric::Field height_w1, height_w2;            // the Leonard term's heights, built on first use
};

// Checks the physics options and, at the start of a run (gungho_init_fields),
// zeroes the vertical wind (zero_w2v_wind) and maps the fields physics needs.
void initialise_physics(Model& model);

// map_physics_fields_alg, from the prognostic fields of the model.
void map_physics_fields(Model& model);

// slow_physics: every scheme is off, so the increments are zero.
void slow_physics(Model& model, const lfric::Field& du, const lfric::Field& dtheta,
                  const std::array<lfric::Field, nummr>& mr);

// calc_phys_predictors_alg (use_wavedynamics): theta_star and u_star.
void calc_phys_predictors(Model& model, const Bundle& rhs_np1, const Bundle& rhs_adv, const Bundle& rhs_n,
                          const Bundle& state);

// calc_phys_predictors_alg without wave dynamics: the state after slow physics.
void calc_phys_predictors_no_dynamics(Model& model, const Bundle& state_after_slow);

// fast_physics: evaporation and condensation, updating mr; du and dtheta are
// the increments to u_star and theta_star.
// u_n: the wind at the start of the step (state_n of the stepper), for the finite-element SKEB options.
void fast_physics(Model& model, const lfric::Field& du, const lfric::Field& dtheta, const lfric::Field* u_n = nullptr);
// smagorinsky_alg with placement 'outer' (UM boundary layer), after fast_physics: the mixing of the state's
// theta, u and rho, added to dtheta, du and the mixing ratios. Does nothing for other placements.
void smagorinsky_outer(Model& model, const lfric::Field& du, const lfric::Field& dtheta, const lfric::Field& theta,
                       const lfric::Field& u, const lfric::Field& rho);

// write_conservation_diag (dry runs): conservation_algorithm's budgets, and
// moisture_conservation_alg's dry-mass and (zero) water lines for a density.
void conservation_algorithm(Model& model);
void moisture_conservation(Model& model, const lfric::Field& rho, const std::array<lfric::Field, nummr>& mr,
                           const std::string& stage);

// Helpers shared with other files.
// Port of qsaturation (physics_common_mod): saturation mixing ratio at
// temperature T (K) and pressure p (mb).
KOKKOS_INLINE_FUNCTION r_def qsaturation(const r_def T, const r_def p) {
  const r_def tk0c = 273.15, qsa1 = 3.8, qsa2 = -17.2693882, qsa3 = 35.86, qsa4 = 6.109;
  if (T > qsa3 && p * lfric::dlibm::exp(qsa2 * (T - tk0c) / (T - qsa3)) > qsa4)
    return qsa1 / (p * lfric::dlibm::exp(qsa2 * (T - tk0c) / (T - qsa3)) - qsa4);
  return 999.0;
}

// sample_w3_to_wtheta_code (64-bit, map_physics_scalars with sample_physics_scalars).
void sample_w3_to_wtheta(Model& model, const lfric::Field& field_wt, const lfric::Field& field_w3);
// get_dA_at_w2: the area of each W2 face.
lfric::Field compute_da_at_w2(Model& model);
// get_rmultiplicity_fv for W2: one over the number of cells sharing each face.
lfric::Field w2_rmultiplicity_fv(Model& model);
lfric::Field compute_da_at_w2(const lfric::Coordinates& coordinates,
                              const std::shared_ptr<const lfric::FunctionSpace>& w2);
void dg_convert_hdiv_native(Model& model, const std::array<lfric::Field, 3>& physical, const lfric::Field& hdiv);
void map_physics_winds_of(Model& model, const lfric::Field& u1, const lfric::Field& u2, const lfric::Field& u3,
                         const lfric::Field& wind);
void split_wind(Model& model, const lfric::Field& u1, const lfric::Field& u2, const lfric::Field& u3,
                const lfric::Field& wind);

}  // namespace gungho_model
