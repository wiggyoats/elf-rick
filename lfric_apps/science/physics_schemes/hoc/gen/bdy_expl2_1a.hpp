// bdy_expl2_1a (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void bdy_expl2_1a(int bl_levels, double* p_theta_levels_p, int land_pts, int* land_index_p, double* u_p_p, double* v_p_p, double* u_0_px_p, double* v_0_px_p, double* pstar_p, double* p_rho_levs_p, double* rho_mix_p, double* rho_wet_tq_p, double* rdz_p, double* rdz_charney_grid_p, double* z_tq_p, double* z_uv_p, double* bt_p, double* bt_gb_p, double* bq_gb_p, double* flandg_p, double* rib_gb_p, double* sil_orog_land_p, double* z0m_eff_gb_p, double* q_p, double* qcf_p, double* qcl_p, double* t_p, double* qw_p, double* tl_p, double* fb_surf_p, double* u_s_p, double* zh_prev_p, double* ho2r2_orog_p, double* sd_orog_p, double* delta_smag_p, double* shear_p, strnewbldiag& bl_diag, double* zh_p, int* ntml_p, int* ntpar_p, lg* l_shallow_p, lg* cumulus_p, double* fqw_p, double* ftl_p, double* rhokh_p, double* rhokm_p, double* e_trb_p, double* tsq_trb_p, double* qsq_trb_p, double* cov_trb_p, double* zhpar_shcu_p, double* tau_fd_x_p, double* tau_fd_y_p, double* visc_m_p, double* visc_h_p, double* rhogamu_p, double* rhogamv_p, double* shallowc_p, double* cu_over_orog_p, double* bl_type_1_p, double* bl_type_2_p, double* bl_type_3_p, double* bl_type_4_p, double* bl_type_5_p, double* bl_type_6_p, double* bl_type_7_p, int* kent_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, int* kent_dsc_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* zhsc_p, int* ntdsc_p, int* nbdsc_p, double* wstar_p, double* wthvs_p, double* uw0_p, double* vw0_p, double* leonard_kl_tke_p);

}  // namespace lfric::physics::hoc
