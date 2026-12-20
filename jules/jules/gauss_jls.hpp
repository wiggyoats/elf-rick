// gauss (JULES jules/science/soil/gauss_jls_mod.f90): tridiagonal solver with optional limits on the solution.
// Fortran dummy list unchanged: gauss(nlevs, npnts, soil_pts, use_lims, soil_index, a, b, c, d, xmin, xmax, x).
// The ERRMSG "divide by zero" strings are only formatted (never printed) in the Fortran: omitted.
// All 2-D arrays are (npnts,nlevs), lower bounds 1; x is INTENT(OUT) (only soil points are set).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void gauss(int nlevs, int npnts, int soil_pts, bool use_lims, V1<int> soil_index, V2<double> a, V2<double> b,
           V2<double> c, V2<double> d, V2<double> xmin, V2<double> xmax, V2<double> x);

}  // namespace lfric::physics
