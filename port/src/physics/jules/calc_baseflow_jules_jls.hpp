// calc_baseflow_jules (JULES jules/science/soil/calc_baseflow_jules_mod.f90): TOPMODEL base flow per layer.
// Dummy list unchanged: b, sthf (npnts,nshyd); ksz (npnts,0:nshyd) (lower bound 0 in dim 2); zdepth(0:nshyd) (V1
// with lo = 0); qbase_l (npnts,nshyd+1); fexp, ti_mean, zw, qbase, top_crit (npnts).
// Both l_vg_soil/l_baseflow_corr branches are ported. The "zw_max too small" warning (jules_print only) is omitted.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void calc_baseflow_jules(int npnts, int nshyd, int soil_pts, V1<int> soil_index, V2<double> b, V1<double> fexp,
                         V2<double> sthf, V1<double> ti_mean, V1<double> zdepth, V1<double> zw, V2<double> ksz,
                         V1<double> qbase, V2<double> qbase_l, V1<double> top_crit);

}  // namespace lfric::physics
