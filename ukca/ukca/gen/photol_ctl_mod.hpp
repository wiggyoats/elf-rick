// photol_ctl_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void photol_ctl(int* error_code_ptr, int row_length, int rows, int model_levels, int jppj, double z_top_of_model, double seconds_since_midnight, double sin_declination, double equation_of_time, int* current_time_p, V2<std::string>& ratj_data, V1<std::string>& ratj_varnames, int* conv_cloud_base_p, int* conv_cloud_top_p, double* land_fraction_p, double* surf_albedo_p, double* longitude_p, double* sin_latitude_p, double* cos_latitude_p, double* tan_latitude_p, double* p_theta_levels_p, double* p_layer_boundaries_p, double* r_theta_levels_p, double* r_rho_levels_p, double* qcl_p, double* qcf_p, double* area_cloud_fraction_p, double* conv_cloud_amount_p, double* conv_cloud_lwp_p, double* ozone_mmr_p, double* so4_aitken_p, double* so4_accum_p, double* aod_sulph_aitk_p, double* aod_sulph_accum_p, double* rad_ctl_jo2_p, double* rad_ctl_jo2b_p, double* t_theta_levels_p, double* photol_rates_2d_p, double* photol_rates_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
