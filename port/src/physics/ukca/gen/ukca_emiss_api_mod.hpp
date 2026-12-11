// ukca_emiss_api_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_get_emission_varlist(V1<std::string>& emiss_species, V1<int>& num_per_species, int& error_code, std::string* error_message_p, std::string* error_routine_p);
void get_registered_ems_info(int& n_2d_ems, int& n_3d_ems, lg& l_ndim_order);

}  // namespace lfric::physics::uk
