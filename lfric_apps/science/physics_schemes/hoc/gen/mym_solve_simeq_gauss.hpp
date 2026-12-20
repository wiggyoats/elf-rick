// mym_solve_simeq_gauss (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_solve_simeq_gauss(double* qq_tsq_k_p, double* qq_qsq_k_p, double* qq_cov_k_p, double* aa_tsq_k_p, double* bb_tsq_k_p, double* cc_tsq_k_p, double* pp_tc_k_p, double* aa_qsq_k_p, double* bb_qsq_k_p, double* cc_qsq_k_p, double* pp_qc_k_p, double* aa_cov_k_p, double* bb_cov_k_p, double* cc_cov_k_p, double* pp_ct_k_p, double* pp_cq_k_p, double* tsq_k_p, double* qsq_k_p, double* cov_k_p);

}  // namespace lfric::physics::hoc
