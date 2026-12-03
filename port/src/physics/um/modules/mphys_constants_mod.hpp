// Mirror of mphys_constants_mod (UM): cx, constp (set in um_physics_init) and the parameters used so far.
#pragma once

namespace lfric::physics::mphys_constants_mod {

constexpr double rmdi = -1073741824.0;  // -32768*32768
inline double cx[201] = {};             // cx(1:200), Fortran index n is cx[n]
inline double constp[201] = {};
constexpr double mp_smallnum = 2.2e-14;
constexpr double mp_one_third = 1.0 / 3.0;

}  // namespace lfric::physics::mphys_constants_mod
