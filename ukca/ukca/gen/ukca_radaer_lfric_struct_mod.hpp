// ukca_radaer_lfric_struct_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void allocate_radaer_lfric_struct(ukca_radaer_lfric_struct& ukca_radaer, glomap_variables_type& glomap_variables);

}  // namespace lfric::physics::uk
