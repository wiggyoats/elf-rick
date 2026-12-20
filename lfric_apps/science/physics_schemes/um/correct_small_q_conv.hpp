// correct_small_q_conv (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void correct_small_q_conv(int ni, int npnts, int nlev, int n_wtrac, int* index1_p, double timestep, double qmin, double* r2rho_th_p, double* dr_across_th_p, double* q_p, std::string field_to_check, std::string conv_type, double* dqbydt_p, void* wtrac_e_p);

}  // namespace lfric::physics
