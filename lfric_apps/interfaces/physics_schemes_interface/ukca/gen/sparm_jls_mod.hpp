// sparm_jls_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void sparm(int land_pts, int nsurft, int* surft_pts_p, int* surft_index_p, double* frac_surft_p, double* canht_pft_p, double* lai_pft_p, double* z0m_soil_gb_p, double* catch_snow_surft_p, double* catch_surft_p, double* z0_surft_p, double* z0h_bare_surft_p, double* ztm_gb_p);

}  // namespace lfric::physics::uk
