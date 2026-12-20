// add_region_parcel (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void add_region_parcel(int n_points, int nc, int* index_ic_p, float* init_mass_p, float* fields_par_p, float* pert_tl_p, float* pert_qt_p, float* par_super_p, float* par_mean_p, float* par_core_p);

}  // namespace lfric::physics::cm
