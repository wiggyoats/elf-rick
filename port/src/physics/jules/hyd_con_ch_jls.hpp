// hyd_con_ch (JULES jules/science/soil/hyd_con_ch_mod.f90, Clapp-Hornberger hydraulic conductivity) and
// hyd_con_ic (hyd_con_ic_mod.f90, the dispatcher on l_vg_soil). Dummy lists unchanged (all arrays (npnts)).
// Not ported (throws): l_vg_soil = .true. (hyd_con_vg) in hyd_con_ic.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void hyd_con_ch(int npnts, int soil_pts, V1<int> soil_index, V1<double> b, V1<double> ks, V1<double> thetak,
                V1<double> k, V1<double> dk_dthk);

void hyd_con_ic(int npnts, int soil_pts, V1<int> soil_index, V1<double> b, V1<double> ks, V1<double> thetak,
                V1<double> k, V1<double> dk_dthk);

}  // namespace lfric::physics
