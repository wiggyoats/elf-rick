// ukca_diags_output_ctl_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_diags_output_ctl(int* error_code_ptr, int row_length, int rows, int model_levels, int n_use_tracers, double z_top_of_model, lg do_chemistry, double* p_tropopause_p, double* p_layer_boundaries_p, double* p_theta_levels_p, double* plumeria_height_p, double* all_tracers_p, A4<double>& photol_rates, diagnostics_type& diagnostics, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
