// sieve (JULES jules/science/soil/sieve_jls_mod.f90): canopy interception and throughfall.
// Dropped (water tracers, l_wtrac_jls = .false.): n_wtrac_jls, r_wtrac, can_wcnt_wtrac, tot_tfall_wtrac,
// tot_tfall_surft_wtrac. All other dummies kept in order. Vectors are (npnts) views.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void sieve(int npnts, int surft_pts, int curr_surft, int nsurft, double timestep, V1<int> surft_index,
           V1<double> area, V1<double> can_cpy, V1<double> r, V1<double> frac, V1<double> can_wcnt,
           V1<double> tot_tfall, V1<double> tot_tfall_surft);

}  // namespace lfric::physics
