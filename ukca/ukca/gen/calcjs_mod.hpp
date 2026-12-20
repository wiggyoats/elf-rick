// calcjs_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void calcjs(int ihmin, int ihmax, double* f_p, double* ppa_p, double* t_p, double* o3col_p, int lnt);

}  // namespace lfric::physics::uk
