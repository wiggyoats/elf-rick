// ukca_mode_tracer_maps_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

int arrayloc(V1<std::string> ch_arr_v, std::string ch_test);
void ukca_aero_tracer_init();

}  // namespace lfric::physics::uk
