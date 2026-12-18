// fastjx_solar2 (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void fastjx_solar2(double timej, V2<double> sinlat_v, V2<double> longitude_v, lg lcal360);

}  // namespace lfric::physics::uk
