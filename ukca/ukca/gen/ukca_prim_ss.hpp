// ukca_prim_ss (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_prim_ss(int row_length, int rows, int model_levels, int verbose, int i_primss_method, double* land_fraction_p, double* seaice_frac_p, double* u_scalar_10m_p, double* tstar_p, double* aer_mas_primss_p, double* aer_num_primss_p);

}  // namespace lfric::physics::uk
