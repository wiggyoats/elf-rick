// photol_calc_ozonecol_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void photol_calc_ozonecol(int* error_code_ptr, int row_length, int rows, int model_levels, double z_top_of_model, double* p_layer_boundaries_p, double* p_layer_centres_p, double* ozone_vmr_p, double* ozonecol_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
