#pragma once

namespace lfric::physics {

// calc_fit_fsat_mod: calc_fit_fsat (UM qxreconf). Arrays 1-based via soil_index as the Fortran.
void calc_fit_fsat(int soil_pts, const int* soil_index, int npnts, const double* fexp, const double* ti_mean,
                   const double* ti_sig, double* gamtot, double zdepth, double* a_fsat, double* c_fsat,
                   double* a_fwet, double* c_fwet);

}  // namespace lfric::physics
