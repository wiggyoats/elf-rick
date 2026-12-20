// ukca_config_specification_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void init_ukca_configuration();
void copy_config_vector_integer(A1<int>& vec_in, A1<int>& vec_out);

}  // namespace lfric::physics::uk
