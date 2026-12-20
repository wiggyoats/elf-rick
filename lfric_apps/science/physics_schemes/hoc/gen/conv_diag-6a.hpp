// conv_diag-6a (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void conv_diag_6a(int row_length, int rows, int bl_levels, double* p_p, double* p_theta_lev_p, double* exner_rho_p, double* rho_only_p, double* rho_theta_p, double* z_full_p, double* z_half_p, double* r_theta_levels_p, lg l_extra_call, lg* no_cumulus_p, double* qcf_p, double* qcl_p, double* cloud_fraction_p, double* pstar_p, double* q_p, double* theta_p, double* exner_theta_levels_p, double* u_p_p, double* v_p_p, double* u_0_p_p, double* v_0_p_p, double* tstar_land_p, double* tstar_sea_p, double* tstar_sice_p, double* z0msea_p, double* flux_e_p, double* flux_h_p, double* ustar_in_p, lg l_spec_z0, double* z0m_scm_p, double* z0h_scm_p, double* tstar_p, lg* land_mask_p, double* frac_land_p, double* ice_fract_p, double* w_copy_p, double* w_max_p, double* conv_prog_precip_p, double* g_ccp_p, double* h_ccp_p, double* ccp_strength_p, double* fb_surf_p, double* ustar_p, int& nscmdpkgs, lg* l_scmdiags_p, double* zh_p, double* zhpar_p, double* dzh_p, double* qcl_inv_top_p, double* z_lcl_p, double* z_lcl_uv_p, double* delthvu_p, double* ql_ad_p, int* ntml_p, int* ntpar_p, int* nlcl_p, lg* cumulus_p, lg* l_shallow_p, lg* l_congestus_p, lg* l_congestus2_p, int* conv_type_p, double* cin_p, double* cape_p, double* wstar_p, double* wthvs_p, double* entrain_coef_p, double* qsat_lcl_p, int& error_code, double* tnuc_new_p, double* tnuc_nlcl_p);

}  // namespace lfric::physics::hoc
