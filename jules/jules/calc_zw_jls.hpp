// calc_zw (JULES jules/science/soil/calc_zw_jls_mod.f90): water table depth by Newton iteration.
// Dummy list unchanged: bexp, sathh, smcl, smclsat, v_sat (npnts,nshyd); smclzw, smclsatzw, zw (npnts).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void calc_zw(int npnts, int nshyd, int soil_pts, V1<int> soil_index, V2<double> bexp, V2<double> sathh,
             V2<double> smcl, V1<double> smclzw, V2<double> smclsat, V1<double> smclsatzw, V2<double> v_sat,
             V1<double> zw);

}  // namespace lfric::physics
