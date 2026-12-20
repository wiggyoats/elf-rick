// ukca_fastjx (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_fastjx(int* error_code_ptr, int row_length, int rows, int model_levels, int jppj, double* p_layer_boundaries_p, double* t_theta_levels_p, double* r_theta_levels_p, double* r_rho_levels_p, double* longitude_p, double* sin_latitude_p, double z_top_of_model, double* sulph_aitk_p, double* sulph_accu_p, double* qcl_p, double* qcf_p, double* area_cloud_fraction_p, double* conv_cloud_lwp_p, int* conv_cloud_top_p, int* conv_cloud_base_p, double* conv_cloud_amount_p, double* aod_sulph_aitk_p, double* aod_sulph_accum_p, double* surf_albedo_p, double* ozone_p, double* land_fraction_p, int* current_time_p, double* photol_rates_fastjx_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
