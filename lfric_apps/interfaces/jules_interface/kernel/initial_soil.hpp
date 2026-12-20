#pragma once
#include <cstdint>

namespace lfric::physics {

// initial_soil_kernel_mod: initial_soil_code (arguments as the Fortran).
void initial_soil_code(int32_t nlayers, double* soil_temperature, double* soil_moisture, int32_t ndf_soil,
                        int32_t undf_soil, const int32_t* map_soil);

}  // namespace lfric::physics
