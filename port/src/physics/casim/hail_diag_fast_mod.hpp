// hail_diag_fast_mod (hail_diag_fast_mod.f90): module hail_diagnostic_fast_mod. Not ported (hail diagnostics).
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

void diagnose_hail_fast(int ixy_inner, int nz, int nq, V2<double> qfields, double& D_max_sfc, double& precip_rate,
                        double& hail_flag, int& ierr);

}  // namespace lfric::physics::casim
