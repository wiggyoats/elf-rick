// albsnow_ts_jls_mod (JULES)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void albsnow_ts(int land_pts, int snow_pts, int* snow_index_p, double* cosz_gb_p, double* albudir_p, double* albudif_p, double* rgrain_p, double* snowmass_p, double* soot_gb_p, double* alb_snow_p);

}  // namespace lfric::physics
