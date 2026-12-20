// canopysnow (JULES jules/science/snow/canopysnow_mod.f90): partition snowfall into canopy interception,
// throughfall and unloading. Fully ported (all i_fix_neg_snow options). Water-tracer arguments dropped
// (n_wtrac_jls, con_snow_wtrac, ls_snow_wtrac, ls_graup_wtrac, snow_can_wtrac, snowfall_wtrac, graupfall_wtrac).
// Dummy shapes: everything is a (land_pts) V1 (surft_index V1<int>); snowfall and graupfall are OUT.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void canopysnow(int land_pts, int surft_pts, double timestep, bool cansnowtile, V1<int> surft_index,
                V1<double> catch_snow, V1<double> con_snow, V1<double> ls_snow, V1<double> ls_graup,
                V1<double> unload_backgrnd_surft, V1<double> melt_surft, V1<double> snow_can, V1<double> snowfall,
                V1<double> graupfall);

}  // namespace lfric::physics
