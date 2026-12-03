// Mirror of mphys_ice_mod (UM): the parameters used so far.
#pragma once

namespace lfric::physics::mphys_ice_mod {

constexpr double rhoi = 100.0;  // ice density [kg m-3]
constexpr double m0 = 1.0e-12, thomo = -40.0, qcf0 = 1.0e4, t_scaling = 0.0384, t_agg_min = -45.0;
constexpr double qcfmin = 1.0e-8;  // mprog_min

}  // namespace lfric::physics::mphys_ice_mod
