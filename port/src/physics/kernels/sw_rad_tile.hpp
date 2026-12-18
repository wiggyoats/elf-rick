#pragma once
#include <cstdint>
#include <vector>

namespace lfric::physics {

// sw_rad_tile_kernel_mod: sw_rad_tile_code (arguments as the Fortran; wavelength_short/long and
// weight_blue are the socrates_init_mod module arrays the Fortran reads). Land albedo: spectral albedo with
// embedded snow; sea ice: the operational NWP scheme; l_albedo_obs
// scales the land albedos to the observed ones and writes albedo_obs_scaling.
void sw_rad_tile_code(int32_t nlayers, int32_t seg_len, double* tile_sw_direct_albedo,
                      double* tile_sw_diffuse_albedo, const double* tile_fraction, const double* leaf_area_index,
                      const double* canopy_height, const double* sd_orog_2d, const double* soil_albedo,
                      const double* soil_roughness, const double* albedo_obs_vis, const double* albedo_obs_nir,
                      double* albedo_obs_scaling, const double* tile_temperature, const double* tile_snow_mass,
                      const double* tile_snow_rgrain, const double* snow_depth, const double* snowpack_density,
                      const double* snow_soot, const double* chloro_sea, const double* sea_ice_thickness,
                      const double* melt_pond_fraction, const double* melt_pond_depth,
                      double* sea_ice_pensolar_frac_direct, double* sea_ice_pensolar_frac_diffuse,
                      const double* u_in_w3, const double* v_in_w3, const double* dz_wth, const double* z0msea,
                      const double* cos_zenith_angle_rts, const double* urbhwr, const double* urbztm,
                      const double* urbalbwl, const double* urbalbrd, int32_t n_band, int32_t ndf_sw_tile,
                      int32_t undf_sw_tile, const int32_t* map_sw_tile, int32_t ndf_tile, int32_t undf_tile,
                      const int32_t* map_tile, int32_t ndf_pft, int32_t undf_pft, const int32_t* map_pft,
                      int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d, int32_t ndf_scal,
                      int32_t undf_scal, const int32_t* map_scal, int32_t ndf_sice, int32_t undf_sice,
                      const int32_t* map_sice, int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3,
                      int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth,
                      const std::vector<double>& wavelength_short, const std::vector<double>& wavelength_long,
                      const std::vector<double>& weight_blue);

}  // namespace lfric::physics
