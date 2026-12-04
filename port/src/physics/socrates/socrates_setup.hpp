// Start-up of the SOCRATES radiation for the kernel ports (lw, sw, lw_mts, sw_mts): the configuration modules,
// socrates_init() (spectral files and MCICA data read from the paths in the &radiation namelist, relative to the
// directory of the configuration file) and the module state the kernels read (aerosol modes, segment limits, the
// mixing ratios of the radiative gases at the model date).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::socrates_setup {

// Idempotent for one configuration file. ncells: columns the radiation kernels are called with.
void init(const lfric::NamelistFile& nml, int ncells);

// gas_calc_all() at the given model time (seconds since the calendar origin of the configuration).
void gas_now(const lfric::NamelistFile& nml, double model_seconds);

}  // namespace lfric::physics::socrates_setup
