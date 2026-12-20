// ukca_time_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void set_time(int* time_data_p);
void set_previous_time(int* time_data_p);

}  // namespace lfric::physics::uk
