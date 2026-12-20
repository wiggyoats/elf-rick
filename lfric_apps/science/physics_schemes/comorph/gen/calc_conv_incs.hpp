// calc_conv_incs (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_conv_incs(int i_call, double* z_theta_p, double* z_rho_p, double* u_p_p, double* v_p_p, double* ustar_p_p, double* vstar_p_p, double* w_p, double* w_work_p, double* u_th_n_p, double* v_th_n_p, double* u_th_np1_p, double* v_th_np1_p, double* theta_star_p, double* q_star_p, double* qcl_star_p, double* qcf_star_p, double* qcf2_star_p, double* qrain_star_p, double* qgraup_star_p, double* cf_liquid_star_p, double* cf_frozen_star_p, double* bulk_cf_star_p, double* dubydt_pout_p, double* dvbydt_pout_p, double* r_w_p, double* theta_inc_p, double* q_inc_p, double* qcl_inc_p, double* qcf_inc_p, double* qcf2_inc_p, double* qrain_inc_p, double* qgraup_inc_p, double* cf_liquid_inc_p, double* cf_frozen_inc_p, double* bulk_cf_inc_p);

}  // namespace lfric::physics::cm
