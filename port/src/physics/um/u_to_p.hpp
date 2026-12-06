// u_to_p (UM)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void u_to_p(double* array_on_u_points_p, int ini_start, int ini_end, int inj_start, int inj_end, int outi_start, int outi_end, int outj_start, int outj_end, int levels, double* array_on_p_points_p);

}  // namespace lfric::physics
