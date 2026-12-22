// Horizontal Smagorinsky mixing (LFRic's smagorinsky_alg with
// conservative_diffusion and density weighting, no UM boundary layer, applied
// by mixing_alg at the end of the time step) and the 3D shear it reads
// (smagorinsky_shear_kernel, from map_physics_fields_alg).
#pragma once

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

// get_dx_at_w2 on the prime mesh: the one field the shear, the horizontal mixing and pmsl_alg share, with its halo state
const lfric::Field& get_dx_at_w2(Model& model);

// smagorinsky_shear_kernel: the shear at Wtheta from the wind over the face
// areas (u_physics), owned cells.
void smagorinsky_shear(Model& model, const lfric::Field& shear, const lfric::Field& u_physics);

// mixing_alg's Smagorinsky part: theta, u and the vapour and cloud-liquid
// mixing ratios gain the mixing increments.
void smagorinsky_mixing(Model& model, const lfric::Field& theta, const lfric::Field& u, const lfric::Field& rho,
                        lfric::r_def dt);

// smagorinsky_alg of the fast physics (placement 'fast', UM boundary layer): the increments only.
void smagorinsky_fast(Model& model, const lfric::Field& theta, const lfric::Field& u, const lfric::Field& rho, const lfric::Field& mr_v,
                      const lfric::Field& mr_cl, const lfric::Field& visc_h, const lfric::Field& visc_m, const lfric::Field& rho_in_wth,
                      lfric::r_def dt, const lfric::Field& dtheta, const lfric::Field& dmv, const lfric::Field& dmcl, const lfric::Field& du);

}  // namespace gungho_model
