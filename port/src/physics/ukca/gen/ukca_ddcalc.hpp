// ukca_ddcalc (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_ddcalc(int row_length, int rows, int bl_levels, int ntype, int npft, double timestep, double* dzl_p, double* zbl_p, double* gsf_p, double* ra_p, double* rb_p, double* rc_p, int* nlev_with_ddep_p, double* zdryrt_p, int len_stashwork, double* stashwork_p);

}  // namespace lfric::physics::uk
