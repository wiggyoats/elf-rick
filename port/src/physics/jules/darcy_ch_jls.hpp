// darcy_ch (JULES jules/science/soil/darcy_ch_mod.f90, Clapp-Hornberger Darcy flux between two soil layers) and
// darcy_ic (darcy_ic_mod.f90, the dispatcher on l_vg_soil). Dummy lists unchanged: b and sathh are (npnts,2),
// every other array (npnts).
// Not ported (throws): l_vg_soil = .true. (darcy_vg) in darcy_ic.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void darcy_ch(int npnts, int soil_pts, double dz1, double dz2, V1<int> soil_index, V2<double> b, V1<double> ks,
              V2<double> sathh, V1<double> sthu1, V1<double> sthu2, V1<double> wflux, V1<double> dwflux_dsthu1,
              V1<double> dwflux_dsthu2);

void darcy_ic(int npnts, int soil_pts, double dz1, double dz2, V1<int> soil_index, V2<double> b, V1<double> ks,
              V2<double> sathh, V1<double> sthu1, V1<double> sthu2, V1<double> wflux, V1<double> dwflux_dsthu1,
              V1<double> dwflux_dsthu2);

}  // namespace lfric::physics
