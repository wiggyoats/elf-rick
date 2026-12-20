// ex_coef (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void ex_coef(int bl_levels, int k_log_layr, strnewbldiag& bl_diag, double* sigma_h_p, double* flandg_p, double* dvdzm_p, double* ri_p, double* rho_wet_tq_p, double* z_uv_p, double* z_tq_p, double* z0m_p, double* zhnl_p, double* zhpar_p, double* zhsc_p, double* zdsc_base_p, int* ntpar_p, int* ntml_nl_p, int* ntdsc_p, int* nbdsc_p, double* cumulus_cth_p, double* rmlmax2_p, double* rneutml_sq_p, double* delta_smag_p, lg* cumulus_p, double* weight_1dbl_p, double& lambda_min, double* zh_local_p, int* ntml_local_p, double* elm_p, double* elh_p, double* elh_rho_p, double* rhokm_p, double* rhokh_p, double* fm_3d_p, double* fh_3d_p, double* tke_loc_p);

}  // namespace lfric::physics::hoc
