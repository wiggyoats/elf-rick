// calc_kqkt (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_kqkt(int n_points, float area_coef, float* n_cond_p, float* r_cond_p, float* wf_cond_p, float* rho_dry_p, float* kq_cond_p, float* kt_cond_p);

}  // namespace lfric::physics::cm
