// Mirror of fsd_parameters_mod (radiation_control) and the assignments LFRic
// makes to it (um_domain_init_mod for fsd_eff_lam, um_physics_init_mod for
// f_cons). Only what is needed so far.
#pragma once

#include <cmath>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::fsd_parameters_mod {

inline double f_cons[3];
inline double fsd_eff_lam;
inline double fsd_eff_phi;

// um_physics_init_mod: f_cons (cld_fsd_hill); um_domain_init_mod: fsd_eff_lam.
// The microphysics/radiation guard is true for the BOMEX case (UM microphysics).
inline void init(const lfric::NamelistFile& nml) {
  if (nml.get_logical("cloud", "cld_fsd_hill")) {
    f_cons[0] = 0.016;
    f_cons[1] = 2.76;
    f_cons[2] = -0.09;
  }
  // pi_over_180 = degrees_to_radians = PI / 180 with PI = 4 * atan(1)
  const double PI = 4.0 * std::atan(1.0);
  const double pi_over_180 = PI / 180.0;
  if (nml.get_logical("cloud", "use_fsd_eff_res")) {
    fsd_eff_lam = 1.25 * pi_over_180;
    fsd_eff_phi = 1.25 * pi_over_180;
  } else {
    // delta_lambda from the mesh (um_domain_init_mod): not ported
    throw std::runtime_error("fsd_parameters_mod: use_fsd_eff_res=false not ported");
  }
}

}  // namespace lfric::physics::fsd_parameters_mod
