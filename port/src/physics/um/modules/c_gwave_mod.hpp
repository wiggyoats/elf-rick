// Mirror of c_gwave_mod (UM): the gravity-wave drag constants used by the orographic drag.
#pragma once

namespace lfric::physics::c_gwave_mod {

constexpr double lambdaz_min = 250.0;
constexpr double lambdaz_max = 3000.0;
constexpr double nsq_neutral = 1.0e-6;
constexpr double zav_converge = 0.05;
constexpr int zav_iterate = 5;
constexpr double beta_fix = 100.0;
constexpr double frac_wl = 1.0;

}  // namespace lfric::physics::c_gwave_mod
