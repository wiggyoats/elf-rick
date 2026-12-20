// mym_solve_simeq (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_solve_simeq(int bl_levels, double* qq_tsq_p, double* qq_qsq_p, double* qq_cov_p, double* aa_tsq_p, double* bb_tsq_p, double* cc_tsq_p, double* pp_tc_p, double* aa_qsq_p, double* bb_qsq_p, double* cc_qsq_p, double* pp_qc_p, double* aa_cov_p, double* bb_cov_p, double* cc_cov_p, double* pp_ct_p, double* pp_cq_p, double* tsq_p, double* qsq_p, double* cov_p);

}  // namespace lfric::physics::hoc
