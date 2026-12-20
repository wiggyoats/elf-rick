// Mirror of jules_hydrology_mod (JULES): ti_wetl, zw_max, nfita (set in jules_physics_init_mod).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_hydrology_mod {

inline int nfita = 30;
inline double ti_wetl = 1.5;
inline double zw_max = 6.0;
inline bool l_limit_gsoil = false;  // module default (not set by LFRic); used by physiol

}  // namespace lfric::physics::jules_hydrology_mod

// ---- added for hydrol / calc_baseflow_jules / soil_hyd_wt (HYD_A) ----
// Module defaults of jules_hydrology_mod; jules_physics_init_mod sets l_hydrology, l_inland, l_var_rainfrac from the
// namelist, l_top = .true., nfita = 30, ti_max = 10, ti_wetl = 1.5, zw_max = 6. l_pdm, l_wetland_unfrozen and
// l_baseflow_corr (.true.) are not set by LFRic (module defaults).
namespace lfric::physics::jules_hydrology_mod {
inline bool l_hydrology = false, l_top = true, l_pdm = false, l_wetland_unfrozen = false, l_baseflow_corr = true,
            l_var_rainfrac = false, l_inland = false;
inline double ti_max = -32768.0 * 32768.0;  // rmdi until init_hydrology

// jules_physics_init_mod, the jules_hydrology part (idempotent).
inline void init_hydrology(const lfric::NamelistFile& nml) {
  l_hydrology = nml.get_logical("jules_hydrology", "l_hydrology");
  l_inland = nml.get_logical("jules_hydrology", "l_inland");
  l_var_rainfrac = nml.get_logical("jules_hydrology", "l_var_rainfrac", false);
  l_top = true;
  nfita = 30;
  ti_max = 10.0;
  ti_wetl = 1.5;
  zw_max = 6.0;
}
}  // namespace lfric::physics::jules_hydrology_mod
