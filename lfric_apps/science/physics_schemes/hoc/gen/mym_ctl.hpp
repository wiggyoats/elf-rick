// mym_ctl (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_ctl(int bl_levels, int levflag, strnewbldiag& bl_diag, double* z_uv_p, double* z_tq_p, double* u_p_p, double* v_p_p, double* qw_p, double* tl_p, double* t_p, double* q_p, double* qcl_p, double* qcf_p, double* bq_gb_p, double* bt_gb_p, double* rho_mix_p, double* rho_wet_tq_p, double* fqw_p, double* ftl_p, double* dtldzm_p, double* dqwdzm_p, double* dudz_p, double* dvdz_p, double* dbdz_p, double* dvdzm_p, double* delta_smag_p, double* p_theta_levels_p, double* p_half_p, double* u_s_p, double* fb_surf_p, double* pstar_p, double* e_trb_p, double* tsq_trb_p, double* qsq_trb_p, double* cov_trb_p, double* rhokm_p, double* rhokh_p, double* zhpar_shcu_p, double* visc_m_p, double* visc_h_p, double* rhogamu_p, double* rhogamv_p, double* rhogamt_p, double* rhogamq_p, double* leonard_kl_tke_p);

}  // namespace lfric::physics::hoc
