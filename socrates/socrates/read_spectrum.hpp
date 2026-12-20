// read_spectrum (SOCRATES)
#pragma once

#include <string>

#include "socrates/fio.hpp"
#include "socrates/def_spectrum.hpp"

namespace lfric::physics {

void read_spectrum(std::string file_spectral, strspecdata& sp);

}  // namespace lfric::physics
