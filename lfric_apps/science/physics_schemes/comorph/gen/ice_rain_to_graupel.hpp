// ice_rain_to_graupel (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void ice_rain_to_graupel(int n_points, int nc_col_cf, int* index_ic_col_cf_p, int& nc_graup, int* index_ic_graup_p, float* dq_col_cf_p, float* dq_col_rain_tot_p, float* q_rain_p, float* kq_rain_p, float* kt_rain_p, float* n_cf_p, float* n_rain_p, float* q_loc_cf_p, float* q_loc_rain_p, float* q_cf_p, float* q_graup_p, float* dq_frz_cf_p, float* dq_frz_graup_p, float* kq_graup_p, float* kt_graup_p);

}  // namespace lfric::physics::cm
