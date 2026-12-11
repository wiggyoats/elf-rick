// trsrce-trsrce2a (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void trsrce(int rows, int row_length, int offx, int offy, int halo_i, int halo_j, double* r_theta_levels_p, double* r_rho_levels_p, double* theta_p, double* q_p, double* qcl_p, double* qcf_p, double* exner_p, double* rho_p, V2<double> tracer_v, V2<double> srce_v, int level, double timestep, int i_hour, int i_minute, double amp);

}  // namespace lfric::physics::uk
