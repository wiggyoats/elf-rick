// entrain_fields (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void entrain_fields(int n_points, int n_points_par_super, int n_points_ent_super, int n_fields_tot, float* ent_mass_d_p, float* massflux_d_p, float* ent_fields_p, float* par_fields_p);

}  // namespace lfric::physics::cm
