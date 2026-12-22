// mphys_reflec (UM large_scale_precipitation/mphys_reflec.f90): the radar reflectivity of the hydrometeors of one level (real_lsprec).
#pragma once

namespace lfric::physics {

// Only the total is made: dbz_g, dbz_i, dbz_i2, dbz_l and dbz_r leave the Fortran's kernel nowhere. There is no second ice (l_crystals is .false.).
void mphys_reflec(int points, const float* rho, const float* t, const float* qgraup, const float* qcf, const float* qrain, const float* qcl,
                  const float* ndrop, const float* cfice, const float* cfliq, const float* cfrain, const float* cfgraup, const float* tcg,
                  float* dbz_tot);

}  // namespace lfric::physics
