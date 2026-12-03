// cor_engy_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void cor_engy_6a(int npnts, int nconv, int nlev, int n_wtrac, int* index1_p, double timestep, double* p_layer_boundaries_p, double* exner_layer_centres_p, double* exner_rho_p, double* r_theta_p, double* r_rho_p, double* rho_dry_p, double* r2rho_p, double* rho_theta_p, double* rho_dry_theta_p, double* dr_across_rh_p, double* dubydt_p, double* dvbydt_p, double* dqclbydt_p, double* dqcfbydt_p, double* rain_p, double* snow_p, double* q_p, double* qcl_p, double* qcf_p, double* u_p, double* v_p, double* dthbydt_p, double* dqbydt_p, void* wtrac_e_p);

}  // namespace lfric::physics
