// Port of large_scale_precipitation/CASIM/casim_set_dependent_switches_mod.f90
// (module casim_set_dependent_switches_mod). Overrides defaults held in casim_switches from the
// run_precip (mphys_inputs_mod) values. casim_print_dependent_switches only prints: not ported.
#pragma once

namespace lfric::physics::casim {

namespace casim_set_dependent_switches_mod {
// module variables (no initial value in the Fortran: static storage = false)
inline bool l_process = false;
inline bool l_passivenumbers = false;
inline bool l_passivenumbers_ice = false;
}  // namespace casim_set_dependent_switches_mod

void casim_set_dependent_switches();

}  // namespace lfric::physics::casim
