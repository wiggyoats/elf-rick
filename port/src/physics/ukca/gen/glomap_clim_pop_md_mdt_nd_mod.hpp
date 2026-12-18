// glomap_clim_pop_md_mdt_nd_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_calc_md_mdt_nd(int i_mode_setup_local, int n_points, glomap_variables_type& glomap_variables_local, double* aird_p, double* mmr1d_p, double* nmr1d_p, double* md_p, double* mdt_p, double* nd_p);

}  // namespace lfric::physics::uk
