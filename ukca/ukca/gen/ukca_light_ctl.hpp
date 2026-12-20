// ukca_light_ctl (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_light_ctl(int rows, int row_length, double delta_lambda, double delta_phi, int p_levels, int* conv_base_lev_p, int* conv_top_lev_p, int* mask_p, double* lat_p, double* area_p, double* r_theta_levels_p, double* r_rho_levels_p, double* p_centres_p, double* p_boundaries_p, double* ext_cg_flash_p, double* ext_ic_flash_p, double* n_gridbox_p, double* no2_to_air_p);

}  // namespace lfric::physics::uk
