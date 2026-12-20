#pragma once

namespace lfric::physics {

// freeze_soil_mod: freeze_soil (JULES). smcl, tsoil, sthu, sthf are (npnts, nshyd) column-major.
void freeze_soil(int npnts, int nshyd, const double* b, const double* dz, const double* sathh, const double* smcl,
                 const double* tsoil, const double* v_sat, double* sthu, double* sthf);

}  // namespace lfric::physics
