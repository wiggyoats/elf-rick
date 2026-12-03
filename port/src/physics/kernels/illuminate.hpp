#pragma once
#include <cstdint>

namespace lfric::physics {

// illuminate_kernel_mod: illuminate_code (arguments as the Fortran).
void illuminate_code(int32_t nlayers, double* cos_zenith_angle, double* lit_fraction,
                     double* cos_zenith_angle_rts, double* lit_fraction_rts, double* lit_fraction_cosp,
                     double* stellar_irradiance_rts, double* sin_stellar_declination_rts,
                     double* stellar_eqn_of_time_rts, double* orographic_correction_rts,
                     const double* slope_angle, const double* slope_aspect, const double* horizon_angle,
                     const double* horizon_aspect, const double* latitude, const double* longitude,
                     int32_t timestep, double dt, int32_t current_year, int32_t day_of_year, double second_of_day,
                     int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d, int32_t ndf_h_ang, int32_t undf_h_ang,
                     const int32_t* map_h_ang, int32_t ndf_h_asp, int32_t undf_h_asp, const int32_t* map_h_asp);

}  // namespace lfric::physics
