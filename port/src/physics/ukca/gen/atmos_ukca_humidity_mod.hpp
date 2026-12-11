// atmos_ukca_humidity_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void atmos_ukca_humidity(int row_length, int rows, int model_levels, lg l_using_rh, lg l_using_rh_clr, lg l_using_svp, double* t_theta_levels_p, double* p_theta_levels_p, double* q_mr_p, A3<double>& qcf_mr, A3<double>& cloud_liq_frac, A3<double>& cloud_frac, A3<double>& rel_humid_frac, A3<double>& rel_humid_frac_clr, A3<double>& svp);
void calc_clear_sky_rh(int row_length, int rows, int model_levels, V3<double> q_mr_v, V3<double> qsatmr_ice_wat_v, V3<double> qsatmr_wat_v, V3<double> qcf_mr_v, V3<double> cloud_liq_frac_v, V3<double> cloud_frac_v, V3<double> rel_humid_frac_clr_v);

}  // namespace lfric::physics::uk
