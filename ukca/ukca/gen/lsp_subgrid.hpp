// lsp_subgrid (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void lsp_qclear_64b(double* q_p, double* qsmr_p, double* qsmr_wat_p, double* qcf_p, double* cloud_liq_frac_p, double* cloud_frac_p, double* rhcrit_p, double* q_clear_p, int npnts);

}  // namespace lfric::physics::uk
