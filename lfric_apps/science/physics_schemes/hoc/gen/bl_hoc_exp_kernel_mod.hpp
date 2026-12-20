// bl_hoc_exp_kernel_mod (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void bl_hoc_exp_code(int nlayers, int seg_len, double* theta_in_wth_p, double* rho_in_w3_p, double* rho_in_wth_p, double* wetrho_in_wth_p, double* exner_in_w3_p, double* exner_in_wth_p, double* u_in_w3_p, double* v_in_w3_p, double* w_in_wth_p, double* m_v_n_p, double* m_cl_n_p, double* m_ci_n_p, double* height_w3_p, double* height_wth_p, double* dz_wth_p, double* rdz_w3_p, double* dtrdz_wth_p, double* shear_p, double* delta_p, double* zh_2d_p, int* ntml_2d_p, int* cumulus_2d_p, double* tile_fraction_p, double* sd_orog_2d_p, double* peak_to_trough_orog_p, double* silhouette_area_orog_p, double* tile_temperature_p, double* cf_bulk_p, double* cf_liquid_p, double* tnuc_p, double* tnuc_nlcl_p, double* visc_m_blend_p, double* visc_h_blend_p, double* dw_bl_p, double* rhokm_bl_p, double* surf_interp_p, double* rhokh_bl_p, double* tke_bl_p, double* tsq_bl_p, double* qsq_bl_p, double* cov_bl_p, double* zhpar_shcu_2d_p, double* rhogamu_w3_p, double* rhogamv_w3_p, double* leonard_klm_tke_p, double* leonard_klh_tke_p, double* bq_bl_p, double* bt_bl_p, double* moist_flux_bl_p, double* heat_flux_bl_p, double* dtrdz_tq_bl_p, double* fd_taux_p, double* fd_tauy_p, double* sea_u_current_p, double* sea_v_current_p, V1<double>& master_length, double* gradrinr_p, V1<double>& rhogamu_bl, V1<double>& rhogamv_bl, V1<double>& rhogamt_bl, V1<double>& rhogamq_bl, V1<double>& tke_shr_prod, V1<double>& tke_boy_prod, V1<double>& tke_dissp, V1<double>& sm25, V1<double>& sh25, V1<double>& dbdz, V1<double>& dvdzm, double* z0m_eff_p, double* ustar_p, double* z_lcl_p, double* inv_depth_p, double* qcl_at_inv_top_p, int* shallow_flag_p, double* uw0_flux_p, double* vw0_flux_p, double* lcl_height_p, double* parcel_top_p, int* level_parcel_top_p, double* wstar_2d_p, double* thv_flux_p, double* parcel_buoyancy_p, double* qsat_at_lcl_p, int* bl_type_ind_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_surf, int undf_surf, int* map_surf_p, int ndf_bl, int undf_bl, int* map_bl_p);

}  // namespace lfric::physics::hoc
