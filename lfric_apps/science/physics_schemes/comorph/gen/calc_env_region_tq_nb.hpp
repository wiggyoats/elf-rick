// calc_env_region_tq_nb (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_env_region_tq_nb(int n_points, int n_points_super, float* temperature_p, float* q_vap_p, float* cloudfracs_p, float* qc_tot_p, float* q_cond_loc_p, float* qsat_liq_p, float* dqsatdt_liq_p, float* qsat_ice_p, float* dqsatdt_ice_p, float* dtv_dt_p, float* dtv_dqv_p, float* dtv_dqc_p, float* frac_r_p, float* temperature_r_p, float* q_vap_r_p);

}  // namespace lfric::physics::cm
