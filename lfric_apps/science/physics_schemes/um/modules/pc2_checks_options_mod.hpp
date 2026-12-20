// Run-time options read by pc2_checks, from the UM modules that hold them
// (cloud_inputs_mod, mphys_inputs_mod, science_fixes_mod, gen_phys_inputs_mod,
// free_tracers_inputs_mod), set as um_physics_init_mod sets them for the
// pc2 cloud scheme. Other schemes/options throw.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::pc2_checks_options_mod {

inline int i_pc2_checks_cld_frac_method = 0;  // cloud_inputs_mod
inline bool l_ensure_min_in_cloud_qcf = false;
inline bool l_ensure_max_in_cloud_pc2 = false;
inline bool l_pc2_checks_sdfix = false;       // science_fixes_mod (set .true. in um_physics_init)
inline bool l_mcr_qcf2 = false;               // mphys_inputs_mod
inline bool l_casim = false;
inline bool l_mr_physics = false;             // gen_phys_inputs_mod
inline bool l_wtrac = false;                  // free_tracers_inputs_mod
inline bool initialised = false;

inline void init(const lfric::NamelistFile& nml) {
  if (initialised) return;
  l_mr_physics = true;  // um_control_init_mod: LFRic only supports mixing ratios
  l_pc2_checks_sdfix = true;
  const std::string scheme = nml.get_string("cloud", "scheme");
  if (scheme != "pc2") throw std::runtime_error("pc2_checks: cloud scheme " + scheme + " not ported");
  i_pc2_checks_cld_frac_method = 2;
  l_ensure_min_in_cloud_qcf = false;
  l_ensure_max_in_cloud_pc2 = nml.get_logical("cloud", "l_ensure_max_in_cloud_pc2");
  if (nml.get_logical("microphysics", "microphysics_casim", false)) {
    l_casim = true;
    l_mcr_qcf2 = true;
  }
  initialised = true;
}

}  // namespace lfric::physics::pc2_checks_options_mod
