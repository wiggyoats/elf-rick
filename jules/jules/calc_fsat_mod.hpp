#pragma once

namespace lfric::physics {

// calc_fsat_mod: calc_fsat (JULES). Arrays are the Fortran's (1-based soil_index into the 0-based pointers).
void calc_fsat(int npnts, int soil_pts, bool l_gamtot, const int* soil_index, const double* ti_mean,
               const double* ti_sig, const double* top_crit, const double* wutot, double* gamtot, double* fsat,
               double* fwetl);

}  // namespace lfric::physics
