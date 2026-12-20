// The momentum terms of the vector-invariant semi-implicit formulation.
#pragma once

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

// compute_vorticity_alg (vorticity in W1): xi from the wind u.
void compute_vorticity(Model& model, const lfric::Field& xi, const lfric::Field& u);
// r_u += the weak gradient of the kinetic energy of u.
void kinetic_energy_gradient(Model& model, const lfric::Field& r_u, const lfric::Field& u,
                             const lfric::kernels::QuadratureViews& q);
// r_u -= the weak form of xi x u.
void vorticity_advection(Model& model, const lfric::Field& r_u, const lfric::Field& u, const lfric::Field& xi,
                         const lfric::kernels::QuadratureViews& q);

}  // namespace gungho_model
