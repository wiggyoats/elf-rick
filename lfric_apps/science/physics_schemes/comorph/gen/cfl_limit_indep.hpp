// cfl_limit_indep (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void cfl_limit_indep_fallback(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, cmpr_type* cmpr_any_p, double* layer_mass_p, fields_type& fields_np1, res_source_type* res_source_p, res_source_type* fallback_res_source_p, parcel_type* fallback_par_gen_p, float* scaling_p);
void cfl_limit_indep(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, cmpr_type* cmpr_any_p, double* layer_mass_p, fields_type& fields_np1, res_source_type* res_source_p, float* scaling_p);

}  // namespace lfric::physics::cm
