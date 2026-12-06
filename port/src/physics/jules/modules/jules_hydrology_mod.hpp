// Mirror of jules_hydrology_mod (JULES): ti_wetl, zw_max, nfita (set in jules_physics_init_mod).
#pragma once

namespace lfric::physics::jules_hydrology_mod {

inline int nfita = 30;
inline double ti_wetl = 1.5;
inline double zw_max = 6.0;
inline bool l_limit_gsoil = false;  // module default (not set by LFRic); used by physiol

}  // namespace lfric::physics::jules_hydrology_mod
