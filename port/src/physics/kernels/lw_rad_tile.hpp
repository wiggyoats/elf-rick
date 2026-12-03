#pragma once
#include <cstdint>

namespace lfric::physics {

// lw_rad_tile_kernel_mod: lw_rad_tile_code (arguments as the Fortran).
void lw_rad_tile_code(int32_t nlayers, int32_t seg_len, double* tile_lw_albedo, double* tile_lw_grey_albedo,
                      const double* tile_fraction, const double* tile_temperature, const double* tile_snow_mass,
                      const double* leaf_area_index, const double* canopy_height, const double* soil_roughness,
                      const double* urbztm, const double* urbemisc, int32_t n_band, int32_t ndf_lw_tile,
                      int32_t undf_lw_tile, const int32_t* map_lw_tile, int32_t ndf_tile, int32_t undf_tile,
                      const int32_t* map_tile, int32_t ndf_pft, int32_t undf_pft, const int32_t* map_pft,
                      int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d);

}  // namespace lfric::physics
