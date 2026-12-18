// ukca_prim_du_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_prim_du(int row_length, int rows, int model_levels, int ndiv, int verbose, double* dust_flux_p, double* aer_num_primdu_p, double* aer_mas_du_primdu_p);

}  // namespace lfric::physics::uk
