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

// The model time the time-varying gases hold in an integrated run (the app sets it at the end of every step, as the
// driver does with gas_calc_all); the kernels of a captured-call test, which have no model, leave it negative.
inline double& model_seconds_override() {
  static double v = -1.0;
  return v;
}

}  // namespace lfric::physics::socrates_setup
