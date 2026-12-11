// asad_inicnt_col_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_inicnt_col(std::string species, double* y_out_p, int klen, int ix, int jy);

}  // namespace lfric::physics::uk
