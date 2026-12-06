// Port of casim/preconditioning.f90 (module preconditioning).
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

namespace preconditioning {
inline A2<lg> precondition;  // allocated in micro_main
}

void preconditioner(int ixy_inner, V2<double> qfields);

}  // namespace lfric::physics::casim
