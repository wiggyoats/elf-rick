// asad_ftoy (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_ftoy(lg ofirst, int& iter, int num_iter, int n_points, int ix, int jy, int nlev);

}  // namespace lfric::physics::uk
