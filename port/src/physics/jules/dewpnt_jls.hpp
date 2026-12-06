// dewpnt (JULES jules/science/surface/dewpnt_jls.f90).
// Fortran arguments (dr_hook omitted): q(p_field), p(p_field), t(p_field), p_field, td(p_field) OUT (flat, 1-based
// in Fortran; here plain pointers, element 0 = Fortran element 1).
#pragma once

namespace lfric::physics {

void dewpnt(const double* q, const double* p, const double* t, int p_field, double* td);

}  // namespace lfric::physics
