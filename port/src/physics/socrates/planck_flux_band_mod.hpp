// planck_flux_band_mod (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

double planck_flux_band(strspecdata& spectrum, int i_band, double temperature);

}  // namespace lfric::physics
