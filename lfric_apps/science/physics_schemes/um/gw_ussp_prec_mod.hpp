// gw_ussp_prec_mod (UM): the single-precision (real_usprec = real32) copies of the USSP constants
#pragma once

#include "science/physics_schemes/um/modules/g_wave_input_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace gw_ussp_prec_mod {
// thread_local: gw_ussp_prec_set_reals runs at the top of each gw_ussp call (on the calling thread), and the
// routine may run on several threads at once.
inline thread_local float two_omega = 0.0f, ussp_launch_factor = 0.0f, wavelstar = 0.0f, cgw_scale_factor = 0.0f;
}

// gw_ussp_prec_set_reals (gw_ussp_prec_mod.f90)
inline void gw_ussp_prec_set_reals() {
  gw_ussp_prec_mod::two_omega = static_cast<float>(planet_constants_mod::two_omega);
  gw_ussp_prec_mod::ussp_launch_factor = static_cast<float>(g_wave_input_mod::ussp_launch_factor);
  gw_ussp_prec_mod::wavelstar = static_cast<float>(g_wave_input_mod::wavelstar);
  gw_ussp_prec_mod::cgw_scale_factor = static_cast<float>(g_wave_input_mod::cgw_scale_factor);
}

}  // namespace lfric::physics
