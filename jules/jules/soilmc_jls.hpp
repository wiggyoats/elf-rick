// soilmc (JULES jules/science/soil/soilmc_jls_mod.f90): available soil moisture in the top zsmc metres.
// Dummy list unchanged: dz(nshyd), sthu, v_sat, v_wilt (npnts,nshyd), smc(npnts). smc is zeroed for all npnts.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void soilmc(int npnts, int nshyd, int soil_pts, V1<int> soil_index, V1<double> dz, V2<double> sthu,
            V2<double> v_sat, V2<double> v_wilt, V1<double> smc);

}  // namespace lfric::physics
