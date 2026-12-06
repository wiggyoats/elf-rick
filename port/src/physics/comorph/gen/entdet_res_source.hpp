// entdet_res_source (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void entdet_res_source(int n_points, int n_points_entdet_super, int n_points_res_super, int n_fields_tot, lg l_ent, float* entdet_mass_d_p, float* entdet_fields_p, float* res_source_super_p, float* res_source_fields_p);

}  // namespace lfric::physics::cm
