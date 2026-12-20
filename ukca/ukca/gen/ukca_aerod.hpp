// ukca_aerod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_aerod(int row_length, int rows, int ntype, int npft, int nwater, double* t0_p, double* p0_p, double* hflx_p, double* u_s_p, double* canht_p, double* gsf_p, double* zbl_p, double* z0tile_p, double* resa_p, double* rb_p, double* so4_vd_p);

}  // namespace lfric::physics::uk
