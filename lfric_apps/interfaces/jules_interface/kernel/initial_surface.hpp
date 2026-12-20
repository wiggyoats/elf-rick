#pragma once
#include <cstdint>

namespace lfric::physics {

// initial_surface_kernel_mod: initial_surface_code (arguments as the Fortran).
void initial_surface_code(int32_t nlayers, double* tile_fraction, double* leaf_area_index,
                           double* canopy_height, double* tile_temperature, double* tile_lw_grey_albedo,
                           int32_t ndf_tile, int32_t undf_tile, const int32_t* map_tile, int32_t ndf_pft,
                           int32_t undf_pft, const int32_t* map_pft, bool surface_jules = true);

}  // namespace lfric::physics
