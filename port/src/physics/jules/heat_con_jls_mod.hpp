// heat_con (JULES jules/science/soil/heat_con_jls_mod.f90).
// Fortran arguments (dr_hook omitted): npnts, hcon(npnts), sthu(npnts), sthf(npnts), v_sat(npnts),
// hcons(npnts) OUT. All soilhc_method options (1, 2, 3) are ported; LFRic uses 2.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void heat_con(int npnts, V1<double> hcon, V1<double> sthu, V1<double> sthf, V1<double> v_sat, V1<double> hcons);

}  // namespace lfric::physics
