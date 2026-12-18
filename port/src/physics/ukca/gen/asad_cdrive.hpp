// asad_cdrive (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_cdrive(double* ftr_p, double* pp_p, double* pt_p, double* pq_p, double* co2_1d_p, double* cld_f_p, double* cld_l_p, int ix, int jy, int nlev, double* dryrt_p, double* wetrt_p, double* rc_het_p, double* prt_p, int n_points, lg* have_nat_p, lg* stratflag_p, double* h_plus_1d_arr_p);

}  // namespace lfric::physics::uk
