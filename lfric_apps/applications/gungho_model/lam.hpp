// Limited-area models on a periodic mesh with coordinate-based boundaries and
// analytic lateral boundary conditions (lam.cpp): ports of
// limited_area_masks_alg_mod and limited_area_constants_mod (masks and
// blending weights), init_lbcs_analytic_alg, and the algorithms the
// semi-implicit step calls (lam_solver_lbc, calc_rhs_lbc, apply_mask_rhs,
// lam_blend_lbc).
#pragma once

#include <array>
#include <memory>
#include <vector>

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

struct LbcFileState;  // lbc_file.cpp

struct LamFields {
  // The solver masks (create_limited_area_mask): W2 and W3 on every
  // multigrid level (0 is the prime mesh; coarser ones restricted), Wtheta on
  // the prime mesh, and their solver-precision copies.
  std::vector<lfric::Field> mask_w2, mask_w3;
  lfric::Field mask_wtheta;
  std::vector<lfric::SolverField> mask_w2_rs, mask_w3_rs;
  lfric::Field onion_layers;                   // get_onion_layers (lbc_method 'onion_layer'), W3 on the prime mesh
  lfric::Field boundary_w2;                    // create_boundary_mask
  lfric::Field lbc_w2, lbc_w3, lbc_wtheta;     // create_lbc_mask
  lfric::Field blend_w2, blend_w3, blend_wtheta;  // create_blend_mask
  // The lateral boundary conditions (lbc_fields).
  lfric::Field lbc_u, lbc_rho, lbc_exner, lbc_theta;
  std::array<lfric::Field, nummr> lbc_mr;
  lfric::Field boundary_u_driving, boundary_u_diff;
  std::shared_ptr<LbcFileState> file;          // lbc_option 'um2lfric_file': the file's time axis and its fields
  std::vector<lfric::Field> onion_layers_on_mesh;  // onion_layers copied to the other extrusions (shifted mesh)
};

// The masks and the analytic LBC fields, after the prognostic fields are
// initialised (create_lbc_fields, init_lbcs_analytic_alg). u_init is the wind as init_lbcs_analytic_alg sees it.
void lam_initialise(Model& model, const lfric::Field& u_init);

// overwrite_blending_zone_rtran: lam_field takes fill_field's values in the columns whose onion layer exceeds
// rim_width - depth (lbc_method 'onion_layer' only).
void overwrite_blending_zone(Model& model, const lfric::Field& lam_field, const lfric::Field& fill_field, int depth);

// end_of_*_step_alg's overwrite on a limited area with onion layers, near the edge (transport_boundary_depth):
// with transport_overwrite_freq 'final', at the final split step, field_np1 takes field_start's values (the field at
// the start of the transport step); with 'split_step', at every split step, field_in's (the split step's input).
void end_of_transport_step_overwrite(Model& model, const lfric::Field& field_np1, const lfric::Field& field_start,
                                     const lfric::Field& field_in, bool final_split_step);

// Whether the transport overwrites a limited area's blending zone after each method-of-lines stage and substep.
bool lam_mol_overwrite(const Model& model);

// lam_solver_lbc: boundary_u_diff from the wind on the boundary.
void lam_solver_lbc(Model& model, const lfric::Field& u);
// calc_rhs_lbc: tau_r_dt is tau_r dt for the semi-implicit stepper, 2 gamma dt for TR and dt for BDF2.
void calc_rhs_lbc(Model& model, const Bundle& rhs, const lfric::Operator& mm_vel, const lfric::Field& rho_at_u,
                  lfric::r_def tau_r_dt);
// apply_mask_rhs.
void apply_mask_rhs(Model& model, const Bundle& rhs);
// lam_blend_lbc (analytic LBCs).
void lam_blend_lbc(Model& model, const lfric::Field& u, const lfric::Field& exner, const lfric::Field& rho,
                   const lfric::Field& theta);

}  // namespace gungho_model
