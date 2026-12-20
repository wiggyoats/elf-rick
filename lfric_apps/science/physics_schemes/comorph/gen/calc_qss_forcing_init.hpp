// calc_qss_forcing_init (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_qss_forcing_init(int n_points, int n_points_super, int nc, int* index_ic_p, float* dqsatdt_p, float* init_mass_p, float* fields_par_p, float* pert_tl_p, float* pert_qt_p, float* grid_k_p, float* grid_kpdk_p, float* fields_kpdk_p, float* qss_forc_p);

}  // namespace lfric::physics::cm
