// lw_mts_kernel_mod: LW heal/up fluxes for the model timestep from the radiation-timestep
// fluxes, via the "bones" grey-emissivity surface-temperature correction.
#pragma once

#include <cstdint>

namespace lfric::physics {

void lw_mts_code(int32_t nlayers, int32_t n_profile,
                 double* lw_heating_rate, double* lw_down_surf, double* lw_up_surf, double* lw_up_toa,
                 double* lw_up_tile,
                 const double* lw_heating_rate_rts, const double* lw_down_surf_rts,
                 const double* lw_up_surf_rts, const double* lw_up_toa_rts, const double* lw_up_tile_rts,
                 const double* exner_in_wth,
                 const double* tile_fraction, const double* tile_temperature,
                 const double* tile_lw_grey_albedo,
                 bool rad_this_tstep,
                 int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth,
                 int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d,
                 int32_t ndf_tile, int32_t undf_tile, const int32_t* map_tile);

}  // namespace lfric::physics
