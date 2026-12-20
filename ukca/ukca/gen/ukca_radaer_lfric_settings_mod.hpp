// ukca_radaer_lfric_settings_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_radaer_lfric_settings(lg l_ukca_radaer_sustrat, glomap_variables_type& glomap_variables_radaer, ukca_radaer_lfric_struct& ukca_radaer_lfric, int& n_loc_mode, int& n_loc_cpnt);

}  // namespace lfric::physics::uk
