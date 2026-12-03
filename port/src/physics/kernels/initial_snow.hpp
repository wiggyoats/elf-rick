#pragma once
#include <cstdint>

namespace lfric::physics {

// initial_snow_kernel_mod: initial_snow_code (arguments as the Fortran).
void initial_snow_code(int32_t nlayers, double* tile_snow_mass, int32_t* n_snow_layers, double* snow_depth,
                        double* snow_layer_thickness, double* snow_layer_ice_mass, double* snow_layer_temp,
                        int32_t ndf_tile, int32_t undf_tile, const int32_t* map_tile, int32_t ndf_snow,
                        int32_t undf_snow, const int32_t* map_snow);

}  // namespace lfric::physics
