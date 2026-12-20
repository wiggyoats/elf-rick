// ice_nucleation (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void ice_nucleation(int n_points, int& nc_liq, int* index_ic_liq_p, int& nc_ice, int* index_ic_ice_p, float* ref_temp_p, float* q_liq_p, float* q_ice_p, float* temperature_p, float* cp_tot_p, float* dq_frz_tot_p, lg l_diags, int i_liq, int i_ice, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
