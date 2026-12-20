// mym_turbulence (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_turbulence(int bl_levels, int levflag, strnewbldiag& bl_diag, double* z_uv_p, double* z_tq_p, double* vq_p, double* vt_p, double* gtr_p, double* fqw_p, double* ftl_p, double* wb_ng_p, double* dbdz_p, double* dtldz_p, double* dqwdz_p, double* dvdzm_p, double* dudz_p, double* dvdz_p, double* delta_smag_p, double* r_mosurf_p, double* u_s_p, double* fb_surf_p, double* pmz_p, double* phh_p, double* qke_p, double* tsq_p, double* qsq_p, double* cov_p, double* dfm_p, double* dfh_p, double* dfu_cg_p, double* dfv_cg_p, double* dft_cg_p, double* dfq_cg_p, double* leonard_kl_tke_p);

}  // namespace lfric::physics::hoc
