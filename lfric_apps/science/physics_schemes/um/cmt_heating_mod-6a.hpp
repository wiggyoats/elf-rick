// cmt_heating_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void cmt_heating(int npnts, int nlev, double* z_theta_p, double* z_rho_p, double* exner_layer_centres_p, double* u_p, double* v_p, double* dubydt_p, double* dvbydt_p, double* dthbydt_p);

}  // namespace lfric::physics
