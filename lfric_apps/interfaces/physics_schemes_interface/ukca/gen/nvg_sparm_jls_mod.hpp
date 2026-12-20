// nvg_sparm_jls_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void nvg_sparm(int land_pts, int* surft_pts_p, int* surft_index_p, double* z0m_soil_gb_p, double* ztm_gb_p, double* catch_t_p, double* z0_t_p);

}  // namespace lfric::physics::uk
