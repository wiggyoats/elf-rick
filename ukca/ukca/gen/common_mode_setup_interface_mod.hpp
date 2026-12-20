// common_mode_setup_interface_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void common_mode_setup_interface(glomap_variables_type& glomap_variables_local, int i_mode_setup_in, lg l_radaer_in, int i_tune_bc_in, lg l_fix_nacl_density_in, lg l_fix_ukca_hygroscopicities_in, lg l_dust_mp_ageing);

}  // namespace lfric::physics::uk
