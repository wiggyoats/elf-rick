// asad_sparse_vars (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void setup_spfuljac();
void spfuljac(int n_points, double cdt, double min_pivot, int* nonzero_map_p, double* spfj_p);
void splinslv2(int n_points, double* bb_p, double* xx_p, double min_pivot, double max_val, int* nonzero_map_unordered_p, int* modified_map_p, double* spfj_p);
void spresolv2(int n_points, double* bb_p, double* xx_p, double min_pivot, int* modified_map_p, double* spfj_p, double max_val);

}  // namespace lfric::physics::uk
