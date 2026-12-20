// mym_update_covariance (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_update_covariance(int bl_levels, double* z_uv_p, double* z_tq_p, double* qkw_p, double* el_p, double* dfm_p, double* pdt_tsq_p, double* pdt_cov_p, double* pdt_res_p, double* pdq_qsq_p, double* pdq_cov_p, double* pdq_res_p, double* pdc_cov_p, double* pdc_tsq_p, double* pdc_qsq_p, double* pdc_res_p, double* tsq_p, double* qsq_p, double* cov_p);

}  // namespace lfric::physics::hoc
