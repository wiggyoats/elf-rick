// frunoff (JULES jules/science/soil/frunoff_jls_mod.f90): surface runoff from canopy interception.
// Dropped (water tracers, l_wtrac_jls = .false.): n_wtrac_jls, r_wtrac, surf_roff_wtrac, surf_roff_surft_wtrac.
// All other dummies kept in order. Vectors are (npnts) views.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void frunoff(int npnts, int surft_pts, int curr_surft, int nsurft, double timestep, V1<int> surft_index,
             V1<double> area, V1<double> can_cpy, V1<double> can_wcnt, V1<double> infil, V1<double> r,
             V1<double> frac, V1<double> surf_roff, V1<double> surf_roff_surft);

}  // namespace lfric::physics
