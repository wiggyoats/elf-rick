// read_spectrum (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void read_spectrum(std::string file_spectral, strspecdata& sp);

}  // namespace lfric::physics
