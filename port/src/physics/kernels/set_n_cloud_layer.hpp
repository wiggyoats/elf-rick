#pragma once
#include <cstdint>

namespace lfric::physics {

// set_n_cloud_layer_kernel_mod: set_n_cloud_layer_code (arguments as the Fortran).
void set_n_cloud_layer_code(int32_t nlayers, const double* radiative_conv_fraction,
                            const double* radiative_cloud_fraction, int32_t* n_cloud_layers,
                            double cloud_fraction_min, int32_t ndf_wtheta, int32_t undf_wtheta,
                            const int32_t* map_wtheta, int32_t ndf_n_cloud_layers, int32_t undf_n_cloud_layers,
                            const int32_t* map_n_cloud_layers);

}  // namespace lfric::physics
