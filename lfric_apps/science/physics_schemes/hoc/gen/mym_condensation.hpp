// mym_condensation (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_condensation(int bl_levels, int levflag, strnewbldiag& bl_diag, double* qw_p, double* tl_p, double* t_p, double* p_theta_levels_p, double* tsq_p, double* qsq_p, double* cov_p, double* vt_p, double* vq_p, double* q1_p, double* cld_p, double* ql_p);

}  // namespace lfric::physics::hoc
