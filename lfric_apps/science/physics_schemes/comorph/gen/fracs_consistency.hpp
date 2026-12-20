// fracs_consistency (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void fracs_consistency(double* qcl_star_p, double* qcf_star_p, double* qcf2_star_p, double* qrain_star_p, double* qgraup_star_p, double* cf_liquid_star_p, double* cf_frozen_star_p, double* bulk_cf_star_p, double* precfrac_star_p);

}  // namespace lfric::physics::cm
