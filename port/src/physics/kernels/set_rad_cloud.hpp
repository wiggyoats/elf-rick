#pragma once
#include <cstdint>

namespace lfric::physics {

// set_rad_cloud_kernel_mod: set_rad_cloud_code (arguments as the Fortran).
void set_rad_cloud_code(int32_t nlayers, double* radiative_cloud_fraction, double* radiative_conv_fraction,
                        double* conv_liquid_fraction, double* conv_frozen_fraction, double* conv_liquid_mmr,
                        double* conv_frozen_mmr, const double* area_fraction, const double* cca,
                        const double* ccw, const double* temperature_in_wth, double allicetdegc,
                        double starticetkelvin, double zerodegc, int32_t ndf_wtheta, int32_t undf_wtheta,
                        const int32_t* map_wtheta);

}  // namespace lfric::physics
