// ukca_iniasad (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_iniasad(int npoints);
void ukca_iniasad_spatial_vars(int npoints);
void ukca_delasad_spatial_vars();

}  // namespace lfric::physics::uk
