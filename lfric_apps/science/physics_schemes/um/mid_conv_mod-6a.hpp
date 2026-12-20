// mid_conv_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void mid_conv_6a(int nbl, int nlev, int ntra, int n_wtrac, int n_cca_lev, int npnts, int trlev, lg* bland_p, double* w_max_p, double* exner_rho_p, double* exner_layer_centres_p, double* exner_layer_boundaries_p, lg l_q_interact, lg l_tracer, int* midtrig_p, int* ntml_p, int* ntpar_p, int* freeze_lev_p, double* pstar_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* z_theta_p, double* z_rho_p, double* r_theta_p, double* r_rho_p, double* rho_theta_p, double* rho_p, double* rho_dry_theta_p, double* rho_dry_p, double* r2rho_th_p, double* r2rho_p, double* dr_across_th_p, double* dr_across_rh_p, double* conv_prog_precip_p, double* q_p, double* th_p, double timestep, double* ftl_p, double* fqt_p, double* u_p, double* v_p, double* w_p, double* recip_pstar_p, double* qse_p, lg l_scm_convss_dg, double* g_ccp_p, double* h_ccp_p, double* ccp_strength_p, double* cf_frozen_p, double* cf_liquid_p, double* qcf_p, double* qcl_p, double* tracer_p, void* wtrac_e_p, double* w2p_p, double* conv_prog_flx_p, void* scm_convss_dg_p, double* cape_out_p, double* cclwp_p, double* ccw_p, double* cca_p, double* dbcfbydt_p, double* dcffbydt_p, double* dcflbydt_p, double* dqbydt_p, double* dqcfbydt_p, double* dqclbydt_p, double* dthbydt_p, double* dubydt_p, double* dvbydt_p, double* dtrabydt_p, double* detrain_up_p, double* detrain_dwn_p, double* entrain_up_p, double* entrain_dwn_p, int* iccb_p, int* icct_p, double* lcca_p, int* lcbase_p, int* lctop_p, double* rain_p, double* snow_p, double* rain_3d_p, double* snow_3d_p, double* up_flux_p, double* up_flux_half_p, double* dwn_flux_p, lg* l_mid_all_p, double* cca_2d_p, double* uw_mid_p, double* vw_mid_p, double* cfl_limited_p, double* dt_dd_p, double* dq_dd_p, double* area_ud_p, int& error_point, double* tnuc_new_p);

}  // namespace lfric::physics
