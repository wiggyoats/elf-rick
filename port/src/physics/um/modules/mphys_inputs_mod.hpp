// Mirror of mphys_inputs_mod (UM): ai, bi, l_casim, mp_czero, mp_tau_lim.
#pragma once

#include "infrastructure/namelist.hpp"
#include "physics/um/modules/mphys_constants_mod.hpp"

namespace lfric::physics::mphys_inputs_mod {

inline double ai = mphys_constants_mod::rmdi;
inline double bi = mphys_constants_mod::rmdi;
inline bool l_casim = false;
inline double mp_czero = mphys_constants_mod::rmdi;
inline double mp_tau_lim = mphys_constants_mod::rmdi;
inline double mp_dz_scal = mphys_constants_mod::rmdi;

// The assignments of um_physics_init_mod for these items and cx(84), constp(35) (idempotent).
inline void init(const lfric::NamelistFile& nml) {
  ai = nml.get_real("microphysics", "ai");
  bi = 2.00;
  mphys_constants_mod::cx[84] = 1.0;
  mphys_constants_mod::constp[35] = 1.0;
  mp_czero = 10.0;
  mp_tau_lim = 1200.0;
  mp_dz_scal = nml.get_real("microphysics", "mp_dz_scal");
  l_casim = nml.get_logical("microphysics", "microphysics_casim", false);
}

}  // namespace lfric::physics::mphys_inputs_mod
