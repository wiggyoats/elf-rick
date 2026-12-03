// shallow_cmt_incr-shcmtinc4a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void shallow_cmt_incr(int np_field, int npnts, int n_cumulus, int nlevs, int nterm, int* cu_ind_p, int* cu_full_p, int* nlcl_p, int* ntop_p, double* uw_p, double* vw_p, double* phalf_p, double* rho_p, double* zlcl_p, double* dubydt_p, double* dvbydt_p);

}  // namespace lfric::physics
