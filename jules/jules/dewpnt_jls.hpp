// dewpnt (JULES science/surface/dewpnt_jls.f90): the dew point from humidity, pressure and temperature.
#pragma once

namespace lfric::physics {

// dewpnt_mod: dewpnt
void dewpnt(const double* q, const double* p, const double* t, int p_field, double* td);

}  // namespace lfric::physics
