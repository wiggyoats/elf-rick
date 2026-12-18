// ukca_setup_indices (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_indices_nochem();
void ukca_indices_duonly_2mode();
void ukca_indices_orgv1_soto3();
void ukca_indices_sussbcocdu_7mode();

}  // namespace lfric::physics::uk
