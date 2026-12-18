// Mirror of mphys_diags_mod (UM large_scale_precipitation/mphys_diags_mod.f90): the switches for the process
// rate diagnostics the LFRic mphys kernel copies out (autoconv, accretion, rim_cry, rim_agg).
#pragma once

#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::mphys_diags_mod {

inline bool l_praut_diag = false, l_pracw_diag = false, l_piacw_diag = false, l_psacw_diag = false;

// um_ukca_init switches all four on when UKCA asks for them: GLOMAP-mode with nucleation scavenging
// (l_aero_rainout, on unless wet deposition is off, which LFRic never sets).
inline void init(const lfric::NamelistFile& nml) {
  const bool glomap = nml.get_string("section_choice", "aerosol", "none") == "um" &&
                      (nml.get_string("aerosol", "glomap_mode", "off") == "dust_and_clim" ||
                       nml.get_string("aerosol", "glomap_mode", "off") == "ukca");
  l_praut_diag = l_pracw_diag = l_piacw_diag = l_psacw_diag = glomap;
}

}  // namespace lfric::physics::mphys_diags_mod
