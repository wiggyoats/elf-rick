// Horizontal Smagorinsky mixing (LFRic's smagorinsky_alg with
// conservative_diffusion and density weighting, no UM boundary layer, applied
// by mixing_alg at the end of the time step) and the 3D shear it reads
// (smagorinsky_shear_kernel, from map_physics_fields_alg).
#pragma once

#include "apps/gungho_model/gungho_model.hpp"

namespace gungho_model {

// smagorinsky_shear_kernel: the shear at Wtheta from the wind over the face
// areas (u_physics), owned cells.
void smagorinsky_shear(Model& model, const lfric::Field& shear, const lfric::Field& u_physics);

// mixing_alg's Smagorinsky part: theta, u and the vapour and cloud-liquid
// mixing ratios gain the mixing increments.
void smagorinsky_mixing(Model& model, const lfric::Field& theta, const lfric::Field& u, const lfric::Field& rho,
                        lfric::r_def dt);

}  // namespace gungho_model
