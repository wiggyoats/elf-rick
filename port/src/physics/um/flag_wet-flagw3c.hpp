// flag_wet-flagw3c (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void flag_wet(int np_field, int npnts, int nlev, double* th_p, double* exner_layer_centres_p, lg* bwater_p);

}  // namespace lfric::physics
