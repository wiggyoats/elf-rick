// assign_fields (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void assign_fields(double* z_theta_p, double* z_rho_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* r_theta_levels_p, double* rho_dry_th_p, double* w_var_rh_p, double* ftl_p, double* fqw_p, double* fu_rh_p, double* fv_rh_p, double* turb_len_p, double* par_radius_amp_um_p, double* zh_homog_p, double* cca_p, double* ccw_p, double* frac_bulk_conv_p, double* u_th_n_p, double* v_th_n_p, double* w_p, double* temperature_n_p, double* m_v_p, double* m_cl_p, double* m_cf_p, double* m_cf2_p, double* m_r_p, double* m_gr_p, double* cf_liquid_n_p, double* cf_frozen_n_p, double* bulk_cf_n_p, double* u_th_np1_p, double* v_th_np1_p, double* w_work_p, double* theta_star_p, double* q_star_p, double* qcl_star_p, double* qcf_star_p, double* qcf2_star_p, double* qrain_star_p, double* qgraup_star_p, double* cf_liquid_star_p, double* cf_frozen_star_p, double* bulk_cf_star_p, double* precfrac_star_p, lg l_temporary_snow, lg l_temporary_rain, lg l_temporary_graup, A3<double>& q_snow_work, A3<double>& q_rain_work, A3<double>& q_graup_work, grid_type& grid, turb_type& turb, cloudfracs_type& cloudfracs, fields_type& fields_n, fields_type& fields_np1);

}  // namespace lfric::physics::cm
