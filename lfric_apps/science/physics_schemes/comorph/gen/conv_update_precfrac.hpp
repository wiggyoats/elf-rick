// conv_update_precfrac (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void conv_update_precfrac(int i_call, int n_conv_levels, double* qrain_star_p, double* qgraup_star_p, double* cca_bulk_p, double* q_prec_b4_p, double* precfrac_star_p);

}  // namespace lfric::physics::cm
