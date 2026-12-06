// gw_ussp_core_mod (UM): the single-precision core of the USSP spectral gravity-wave drag
#pragma once

namespace lfric::physics {

// real_usprec is real32: every real here is float. Arrays are Fortran column-major, 1-based over `points`;
// the level index runs k_start:k_end (offset k - k_start); udotk and fptot have the direction as third index.
void gw_ussp_core(int points, int launchlev, int k_start, int k_end, float ussp_launch_factor, float wavelstar,
                  float cgw_scale_factor, float two_omega, const float* sin_theta_latitude, const float* rho_th,
                  const float* nbv, const float* udotk, const float* totalppn, float* fptot, bool l_add_cgw);

}  // namespace lfric::physics
