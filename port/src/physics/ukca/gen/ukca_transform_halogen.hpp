// ukca_transform_halogen (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_transform_halogen(int rows, int row_length, int model_levels, int tr_ukca, lg forward, double* tracers_p);
void ukca_setup_lumping();
void transform(int row_length, int rows, int model_levels, int tr_ukca, int n_tracers, int* iposition_p, double* c_tracers_p, int* s_tracers_p, int major, double c_major, lg forward, double* tracers_p);

}  // namespace lfric::physics::uk
