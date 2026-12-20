// ukca_hetero_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_hetero(int n_points, lg* have_nat_p, lg* stratflag_p);
void ukca_solidphase(int n_points);

}  // namespace lfric::physics::uk
