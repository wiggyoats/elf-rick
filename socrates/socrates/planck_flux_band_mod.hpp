// planck_flux_band_mod (SOCRATES)
#pragma once

#include <string>

#include "socrates/fio.hpp"
#include "socrates/def_spectrum.hpp"

namespace lfric::physics {

double planck_flux_band(strspecdata& spectrum, int i_band, double temperature);

}  // namespace lfric::physics
