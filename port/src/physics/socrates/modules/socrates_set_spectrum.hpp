// Mirror of the module variables of socrates_set_spectrum (interface_core): the spectral data read at start-up.
#pragma once

#include <string>

#include "physics/socrates/def_mcica.hpp"
#include "physics/socrates/def_spectrum.hpp"
#include "physics/socrates/frt.hpp"

namespace lfric::physics::socrates_set_spectrum {

constexpr int specnamelength = 64;
inline Fal<std::string, 1> spectrum_array_name;
inline Fal<std::string, 2> mcica_spectrum_name;
inline Fal<strspecdata, 1> spectrum_array;
inline Fal<strmcica, 1> mcica_data_array;

}  // namespace lfric::physics::socrates_set_spectrum
