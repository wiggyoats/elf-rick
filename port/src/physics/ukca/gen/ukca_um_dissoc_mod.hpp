// ukca_um_dissoc_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void strat_photol_init(int theta_field_size);
void strat_photol_dealloc();

}  // namespace lfric::physics::uk
