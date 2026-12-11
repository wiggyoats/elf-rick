// ukca_init (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_init();
void check_settings(ukca_config_spec_type& ukca_config, glomap_config_spec_type& glomap_config);

}  // namespace lfric::physics::uk
