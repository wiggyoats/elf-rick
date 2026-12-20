// sw_mts_kernel_mod: SW model-timestep fluxes from the radiation-timestep fluxes via
// the "bones" solar-zenith-angle correction.
#pragma once

#include <cstdint>

namespace lfric::physics {

void sw_mts_code(int32_t nlayers, int32_t n_profile,
                 double* sw_heating_rate, double* sw_down_surf, double* sw_direct_surf,
                 double* sw_down_blue_surf, double* sw_direct_blue_surf, double* sw_up_surf,
                 double* sw_up_toa, double* sw_direct_toa, double* sw_up_tile, double* sw_up_blue_tile,
                 const double* sw_heating_rate_rts, const double* sw_down_surf_rts,
                 const double* sw_direct_surf_rts, const double* sw_down_blue_surf_rts,
                 const double* sw_direct_blue_surf_rts, const double* sw_up_surf_rts,
                 const double* sw_up_toa_rts, const double* sw_direct_toa_rts, const double* sw_up_tile_rts,
                 const double* sw_up_blue_tile_rts,
                 const double* exner_in_wth, const double* cos_zenith_angle, const double* lit_fraction,
                 const double* cos_zenith_angle_rts, const double* lit_fraction_rts,
                 const double* orographic_correction_rts,
                 int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth,
                 int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d,
                 int32_t ndf_tile, int32_t undf_tile, const int32_t* map_tile);

}  // namespace lfric::physics
