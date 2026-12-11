// ukca_emiss_ctl_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_emiss_ctl(int row_length, int rows, int bl_levels, int model_levels, int n_tracers, int ndiv, double* latitude_p, double* longitude_p, double* sin_latitude_p, double* cos_latitude_p, double* tan_latitude_p, int iyear, int imonth, int iday, int ihour, double timestep, lg l_first, int land_points, int* land_index_p, int* conv_cloud_base_p, int* conv_cloud_top_p, double delta_lambda, double delta_phi, double* r_theta_levels_p, double* surf_area_p, double* cos_zenith_angle_p, double* int_zenith_angle_p, double* land_fraction_p, int* tropopause_level_p, double* r_rho_levels_p, double* t_theta_levels_p, double* p_theta_levels_p, double* p_layer_boundaries_p, double* rel_humid_frac_clr_p, double* mass_p, lg* ls_mask_p, double* rel_humid_frac_p, double* plumeria_height_p, double* theta_p, double* q_p, double* qcl_p, double* qcf_p, double* exner_rho_levels_p, double* rho_r2_p, int* kent_p, int* kent_dsc_p, double* rhokh_rdz_p, double* dtrdz_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* ml_depth_p, double* zhsc_p, double* z_half_p, double* ch4_wetl_emiss_p, double* seaice_frac_p, double* area_p, double* dust_flux_p, V2<double> u_scalar_10m_v, double* tstar_p, double* dms_sea_conc_p, double* chloro_sea_p, double* dust_div1_p, double* dust_div2_p, double* dust_div3_p, double* dust_div4_p, double* dust_div5_p, double* dust_div6_p, double* tracers_p, double* ext_cg_flash_p, double* ext_ic_flash_p, int len_stashwork38, double* stashwork38_p, int len_stashwork50, double* stashwork50_p);

}  // namespace lfric::physics::uk
