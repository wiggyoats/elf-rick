// ukca_surfddr (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_surfddr(int row_length, int rows, int ntype, int npft, double* sinlat_p, double* t0_p, double* p0_p, double* rh_p, double* smr_p, double* u_s_p, double* gsf_p, double* stcon_p, double* t0tile_p, double* lai_ft_p, double* so4_vd_p, double* rc_p, double* o3_stom_frac_p);

}  // namespace lfric::physics::uk
