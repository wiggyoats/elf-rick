// ukca_radaer_lfric_init_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_radaer_lfric_init(int i_mode_setup_in, int i_tune_bc_in, lg l_dust_mp_ageing, lg l_ukca_radaer_sustrat);

}  // namespace lfric::physics::uk
