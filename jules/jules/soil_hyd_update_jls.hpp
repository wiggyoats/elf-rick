// soil_hyd_update (JULES jules/science/soil/soil_hyd_update_mod.f90): saturated and deep-layer moisture contents.
// Dummy list unchanged: dz(nshyd), zdepth(0:nshyd) (V1 with lo = 0), v_sat, smclsat (npnts,nshyd), the rest (npnts).
// (Only called by hydrol on the irrigation path, which is not ported; provided for completeness.)
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void soil_hyd_update(int npnts, int nshyd, int soil_pts, V1<int> soil_index, V1<double> dz, V2<double> v_sat,
                     V1<double> zdepth, V1<double> smclzw, V1<double> sthzw, V2<double> smclsat,
                     V1<double> smclsatzw);

}  // namespace lfric::physics
