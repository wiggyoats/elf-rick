// init_conv6a_mod (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void init_6a_rain(int npnts, int nlev, int n_sh, int n_dp, int n_cg, int n_md, double* rain_3d_sh_p, double* snow_3d_sh_p, double* rain_3d_dp_p, double* snow_3d_dp_p, double* rain_3d_cg_p, double* snow_3d_cg_p, double* rain_3d_md_p, double* snow_3d_md_p, double* ind_cape_reduced_p, double* cape_ts_used_p, double* ind_deep_p, double* ind_shall_p, int* kterm_deep_p, int* kterm_shall_p, int* kterm_congest_p);
void init_6a_w2p(int nlev, int n_sh, int n_dp, int n_cg, int n_md, double* w2p_sh_p, double* w2p_cg_p, double* w2p_md_p, double* w2p_dp_p);
void init_6a_npnts(int npnts, int nlev, int n_cca_lev, int np_field, int n_wtrac, double* dqbydt_p, double* dthbydt_p, double* dqclbydt_p, double* dqcfbydt_p, double* dcflbydt_p, double* dcffbydt_p, double* dbcfbydt_p, double* dqbydt_wtrac_p, double* dqclbydt_wtrac_p, double* dqcfbydt_wtrac_p, double* ccw_p, double* cca_p, double* dt_dd_p, double* dq_dd_p, double* du_dd_p, double* dv_dd_p, double* area_ud_p, double* area_dd_p, double* up_flux_p, double* up_flux_half_p, double* dwn_flux_p, double* entrain_up_p, double* detrain_up_p, double* entrain_dwn_p, double* detrain_dwn_p, double* mf_deep_p, double* mf_congest_p, double* mf_shall_p, double* mf_midlev_p, double* dt_deep_p, double* dt_congest_p, double* dt_shall_p, double* dt_midlev_p, double* dq_deep_p, double* dq_congest_p, double* dq_shall_p, double* dq_midlev_p, double* du_deep_p, double* du_congest_p, double* du_shall_p, double* du_midlev_p, double* dv_deep_p, double* dv_congest_p, double* dv_shall_p, double* dv_midlev_p, double* wqt_flux_sh_p, double* wql_flux_sh_p, double* wthetal_flux_sh_p, double* wthetav_flux_sh_p, double* uw_deep_p, double* vw_deep_p, double* uw_shall_p, double* vw_shall_p, double* uw_mid_p, double* vw_mid_p);
void init_6a_moist(int npnts, int nlev, int np_field, int ntra, double* rho_theta_p, double* rho_dry_theta_p, double* mt_p, double* dubydt_p, double* dvbydt_p, double* dtrabydt_p, lg l_tracer);

}  // namespace lfric::physics
