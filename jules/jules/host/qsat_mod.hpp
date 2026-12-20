// Host interface: the UM's saturation functions JULES calls (qsat_mod). Declared here, defined by the host
// (lfric_apps: science/physics_schemes/um/qsat_mod.cpp).
#pragma once

namespace lfric::physics {

// qsat_wat_mix_real64_1D: mixing ratio, with respect to liquid water.
void qsat_wat_mix(double* qs, const double* t, const double* p, int npnts);
// qsat_wat_real64_1D: specific humidity, with respect to liquid water.
void qsat_wat(double* qs, const double* t, const double* p, int npnts);

// qsat_real64_1D: specific humidity, with respect to ice (below 0 C, water above).
void qsat(double* qs, const double* t, const double* p, int npnts);

// qsat_mix_real64_1D: mixing ratio, with respect to ice (below 0 C, water above).
void qsat_mix(double* qs, const double* t, const double* p, int npnts);

// qsat_wat_mix_real32_1D / qsat_mix_real32_1D (single precision).
void qsat_wat_mix(float* qs, const float* t, const float* p, int npnts);
void qsat_mix(float* qs, const float* t, const float* p, int npnts);

}  // namespace lfric::physics
