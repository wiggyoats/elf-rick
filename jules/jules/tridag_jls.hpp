// tridag (JULES jules/science/snow/tridag_mod.f90): tridiagonal solver. Fully ported.
// Dummy shapes: a, b, c, r, s are (nmax) = V1; the Fortran locals are the same.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void tridag(int nvec, int nmax, V1<double> a, V1<double> b, V1<double> c, V1<double> r, V1<double> s);

}  // namespace lfric::physics
