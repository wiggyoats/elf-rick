// qsat_mod (UM): saturation specific humidity / mixing ratio.
#pragma once

namespace lfric::physics {

// qsat_wat_mix_real64_1D: mixing ratio, with respect to liquid water.
void qsat_wat_mix(double* qs, const double* t, const double* p, int npnts);
// qsat_wat_real64_1D: specific humidity, with respect to liquid water.
void qsat_wat(double* qs, const double* t, const double* p, int npnts);

// qsat_mix_real64_1D: mixing ratio, with respect to ice (below 0 C, water above).
void qsat_mix(double* qs, const double* t, const double* p, int npnts);

}  // namespace lfric::physics
