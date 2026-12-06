// Port of CASIM graupel_embryo.f90 (module graupel_embryo).
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

// graupel_embryos (graupel_embryo.f90)
void graupel_embryos(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields, V2<double> cffields,
                     V2<process_rate> procs);

}  // namespace lfric::physics::casim
