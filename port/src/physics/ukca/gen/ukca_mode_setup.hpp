// ukca_mode_setup (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_mode_duonly_2mode(glomap_variables_type& glomap_variables_local, lg l_radaer_in, int i_tune_bc_in, lg l_fix_nacl_density_in, lg l_fix_ukca_hygroscopicities_in, lg l_dust_mp_ageing);
void ukca_mode_sussbcocdu_7mode(glomap_variables_type& glomap_variables_local, lg l_radaer_in, int i_tune_bc_in, lg l_fix_nacl_density_in, lg l_fix_ukca_hygroscopicities_in, lg l_dust_mp_ageing);
void ukca_mode_allocate_ctl_vars(int ncp, glomap_variables_type& glomap_variables_local);

}  // namespace lfric::physics::uk
